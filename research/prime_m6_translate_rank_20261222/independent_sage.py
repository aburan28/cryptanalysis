"""Independent Sage replay of the finite translated x-kernel and small support."""
import itertools
import json
from sage.all import EllipticCurve, GF, matrix

PANEL = json.load(open('research/prime_m6_translate_rank_20261222/PANEL.json'))

def main():
    for row in PANEL['curves']:
        p, a, b, r, n = (row[k] for k in ('p', 'a', 'b', 'r', 'n'))
        E = EllipticCurve(GF(p), [a, b])
        assert E.cardinality() == r
        found = []
        for x in range(p // 3):
            points = E.lift_x(GF(p)(x), all=True)
            if points:
                y = next(int(P[1]) for P in points if int(P[1]) % 2 == 0)
                found.append(E(GF(p)(x), GF(p)(y)))
            if len(found) == n + 1:
                break
        assert len(found) == n + 1
        base = found[1:]
        entries = []
        for P in base:
            for Q in base:
                S = P + Q
                assert not S.is_zero()
                entries.append(S[0])
        K = matrix(GF(p), n, n, entries)
        rank = int(K.rank())
        assert rank == n
        result = {'p': p, 'r': r, 'n': n, 'rank': rank,
                  'k00': int(K[0, 0]), 'k01': int(K[0, 1]),
                  'cardinality': int(E.cardinality())}
        if p == 4099:
            source_set = set()
            for ids in itertools.combinations(range(n), 6):
                source_set.add(sum((base[i] for i in ids), E(0)))
            result['six_support'] = len(source_set)
            assert len(source_set) == 4073
        assert base[0] + (-base[0]) == E(0)
        assert base[0] + E(0) == base[0]
        assert base[0] + base[0] == 2 * base[0]
        print(json.dumps(result))

if __name__ == '__main__':
    main()
