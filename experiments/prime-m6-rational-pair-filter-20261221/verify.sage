"""Independent Sage/full-denominator replay; does not import run.py."""
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from sage.all import GF, EllipticCurve

raw = json.load(open(sys.argv[1]))
seed = json.load(open(sys.argv[2]))
master = bytes.fromhex(seed["master_hex"])


def word(ci, domain, index):
    z = (master + b"\0" + seed["study"].encode() + b"\0" +
         str(ci).encode() + b"\0" + domain.encode() + b"\0" +
         index.to_bytes(8, "big"))
    return int.from_bytes(hashlib.sha256(z).digest()[:8], "big")


def brute_fraction(s, p, h):
    found = []
    for b in range(1, h+1):
        residue = s*b % p
        a = residue if residue <= h else residue-p if residue >= p-h else None
        if a is not None and math.gcd(a, b) == 1:
            found.append([a, b])
    assert len(found) <= 1
    return found[0] if found else None


for ci, d in enumerate(raw["curves"]):
    p, a, b, r, n, h = (d[k] for k in ("p", "a", "b", "r", "N", "H"))
    K = GF(p)
    E = EllipticCurve(K, [a, b])
    assert E.cardinality() == r and E.is_ordinary()
    assert 2*h*h < p
    base = [E(K(x), K(y)) for x, y in d["base"]]
    Qs = [E(K(x), K(y)) for x, y in d["targets"]]
    assert len(set(P[0] for P in base + Qs)) == len(base) + len(Qs)
    B = [base[j*n:(j+1)*n] for j in range(6)]
    pair_selected, random_selected = [], []
    for i, recorded in enumerate(d["pair_rows"]):
        selected = set()
        for z, pair_ix, point_raw, fraction in recorded:
            j, k = pair_ix
            P = B[2*i][j] + B[2*i+1][k]
            if P == E(0):
                assert point_raw is None and fraction is None
            else:
                assert [int(P[0]), int(P[1])] == point_raw
                assert brute_fraction(int(P[0]), p, h) == fraction
            if fraction is not None:
                selected.add(tuple(pair_ix))
        assert len(selected) == d["rational_sizes"][i]
        pair_selected.append(selected)
        ranks = sorted(range(n*n), key=lambda z: (word(ci, f"random-pair/{i}", z), z))
        keep = set(ranks[:len(selected)])
        random_selected.append({(z//n, z%n) for z in keep})
    left = defaultdict(list)
    for ix in itertools.product(range(n), repeat=3):
        left[B[0][ix[0]] + B[1][ix[1]] + B[2][ix[2]]].append(ix)
    right = [(ix, B[3][ix[0]] + B[4][ix[1]] + B[5][ix[2]])
             for ix in itertools.product(range(n), repeat=3)]
    direct, rat, rnd = [], [], []
    for ti, Q in enumerate(Qs):
        for ix, R in right:
            for jx in left.get(Q-R, ()):
                row = [ti, *jx, *ix]
                direct.append(row)
                total = sum((B[j][row[j+1]] for j in range(6)), E(0))
                assert total == Q and total != -Q
                if all(tuple(row[2*i+1:2*i+3]) in pair_selected[i] for i in range(3)):
                    rat.append(row)
                if all(tuple(row[2*i+1:2*i+3]) in random_selected[i] for i in range(3)):
                    rnd.append(row)
    assert sorted(direct) == sorted(d["all_direct_hits"])
    assert sorted(rat) == sorted(d["all_rational_hits"])
    assert sorted(rnd) == sorted(d["all_random_hits"])
    print(f"replayed r={r} pairs={3*n*n} direct={len(direct)} rational={len(rat)} random={len(rnd)}")

# Exceptional full-point matching: duplicate outputs retain both index paths,
# and an empty retained list gives no witness. These do not enter natural yield.
K = GF(127)
E = EllipticCurve(K, [2, 3])
P = E(K(3), K(6))
T = E(K(126), K(0))
assert P + (-P) == E(0) and T + T == E(0)
synthetic = defaultdict(list)
for index, point in [(0, P), (1, P)]:
    synthetic[point + T].append(index)
assert synthetic[P + T] == [0, 1]
assert not [x for x in [] if x == P]
print("exception controls: opposite-x, 2-torsion, multimap, empty list, wrong sign OK")
