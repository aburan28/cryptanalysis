#!/usr/bin/env python3
"""Independent coordinate-only replay; does not import the measured harness."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = "prime-m6-coordinate-prefix-20261221/v1"
PINS = {
    "SEEDS.json": "e8595cd29bf0892b281f7bc1f5137307c09896f85ebd03024d5baf3f8df7d155",
    "screen.py": "d78eff8ac0ec772c833f0868940c4e074cd4438216fa28b4fe6a000ecb948c04",
    "raw.jsonl": "2d2ce0a56510bfd1a3ec2fe0c98b6205543de2056a74539436405617d725f12d",
}


def add(u, v, p, a):
    if u is None:
        return v
    if v is None:
        return u
    x, y = u
    z, w = v
    if x == z and (y+w) % p == 0:
        return None
    if x == z:
        m = ((3*x*x+a) * pow(2*y, -1, p)) % p
    else:
        m = ((w-y) * pow(z-x, -1, p)) % p
    nx = (m*m-x-z) % p
    return (nx, (m*(x-nx)-y) % p)


def neg(u, p):
    return None if u is None else (u[0], -u[1] % p)


def scalar(u, n, p, a):
    out = None
    while n:
        if n & 1:
            out = add(out, u, p, a)
        n //= 2
        if n:
            u = add(u, u, p, a)
    return out


def point(u):
    return None if u is None else [u[0], u[1]]


def scan(p, a, b, start, length):
    out = []
    for x in range(start, p):
        rhs = (x*x*x+a*x+b) % p
        if rhs == 0:
            out.append((x, 0))
        elif pow(rhs, (p-1)//2, p) == 1:
            y = pow(rhs, (p+1)//4, p)
            assert y*y % p == rhs
            out.append((x, min(y, p-y)))
        if len(out) == length:
            return out
    raise AssertionError("scan exhausted")


def draw(p, r, ti, bi, used):
    cap = (1 << 64) - ((1 << 64) % r)
    retry = 0
    while True:
        data = f"{STUDY}|blind|{p}|{ti}|{bi}|{retry}".encode("ascii")
        candidate = int.from_bytes(hashlib.sha256(data).digest()[:8], "big")
        if candidate < cap and candidate % r not in used:
            result = candidate % r
            used.add(result)
            return result, retry
        retry += 1


def replay_cell(spec, measured):
    p, a, b, r, width, q = (spec[k] for k in
        ("p", "a", "b", "r", "list_length", "prefix_modulus"))
    assert (p, a, b, r, width, q) == tuple(measured[k] for k in ("p", "a", "b", "r", "B", "q"))
    base = scan(p, a, b, 0, 6*width)
    targets = scan(p, a, b, (2*p+2)//3, 32)
    assert len({x for x, y in base}) == 6*width
    assert {x for x, y in base}.isdisjoint({x for x, y in targets})
    pairs = []
    for slot in range(3):
        rows = []
        for i in range(width):
            for j in range(width):
                left, right = 2*slot*width+i, (2*slot+1)*width+j
                rows.append((add(base[left], base[right], p, a), left, right))
        pairs.append(rows)
    prefix = [[row for row in rows if row[0] is not None and row[0][0] % q == 0]
              for rows in pairs]
    random = []
    for slot, rows in enumerate(pairs):
        eligible = [row for row in rows if row[0] is not None]
        ranked = sorted(eligible, key=lambda row: hashlib.sha256(
            f"{STUDY}|thin|{p}|{slot}|{row[1]}|{row[2]}".encode("ascii")).digest())
        chosen = {(row[1], row[2]) for row in ranked[:len(prefix[slot])]}
        random.append([row for row in rows if (row[1], row[2]) in chosen])
    blinds = []
    digest_inputs = hashlib.sha256()
    retry_count = 0
    for ti, target in enumerate(targets):
        used = set()
        cases = []
        for bi in range(64):
            alpha, retry = draw(p, r, ti, bi, used)
            retry_count += retry
            shifted = add(target, scalar(base[0], alpha, p, a), p, a)
            digest_inputs.update(json.dumps([ti, bi, point(target), alpha, point(shifted)],
                                            separators=(",", ":")).encode("ascii"))
            cases.append((alpha, shifted))
        blinds.append(cases)
    assert measured["input_sha256"] == digest_inputs.hexdigest()
    assert measured["blind_retries"] == retry_count
    for arm, lists in (("prefix", prefix), ("random", random)):
        found = {}
        for x, i, j in lists[0]:
            for y, k, l in lists[1]:
                found.setdefault(add(x, y, p, a), []).append((i, j, k, l))
        observed = measured["arms"][arm]
        assert observed["retained_lengths"] == list(map(len, lists))
        assert observed["four_sum_entries"] == len(lists[0])*len(lists[1])
        assert observed["four_sum_unique"] == len(found)
        assert math.isclose(observed["exact_p_rel"], len(found)/r, rel_tol=0, abs_tol=1e-16)
        h = hashlib.sha256()
        probes = successful = hits = 0
        seen = set()
        for ti, cases in enumerate(blinds):
            for bi, (alpha, shifted) in enumerate(cases):
                for third, u, v in lists[2]:
                    need = add(shifted, neg(third, p), p, a)
                    matches = found.get(need, ())
                    probes += 1
                    successful += bool(matches)
                    h.update(json.dumps([ti, bi, u, v, point(need), len(matches)],
                                        separators=(",", ":")).encode("ascii"))
                    for i, j, k, l in matches:
                        total = None
                        for idx in (i, j, k, l, u, v):
                            total = add(total, base[idx], p, a)
                        assert total == shifted
                        row = (ti, alpha, i, j, k, l, u, v)
                        assert row not in seen
                        seen.add(row)
                        hits += 1
        assert (observed["probes"], observed["successful_probes"], observed["verified_hits"],
                observed["distinct_canonical_rows"], observed["transcript_sha256"]) == (
                    probes, successful, hits, len(seen), h.hexdigest())
        assert observed["stored_point_bytes_lower_bound"] == 16*(3*width*width+observed["four_sum_entries"])
        assert observed["hash_lookups"] == probes
        assert observed["hash_insertions"] == observed["four_sum_entries"]
        setup = observed["setup_counts"]
        pr = observed["probe_counts"]
        verify = observed["verification_counts"]
        blind_cost = measured["blind_counts"]
        field = lambda d: d["M"]+d["S"]
        expected_proxy = (field(setup) + (6*width+1)/(len(found)/r) *
                          (field(pr)/probes + field(blind_cost)/(32*64*len(lists[2]))) +
                          (6*width+1)*field(verify)/max(1,hits))
        assert math.isclose(observed["optimistic_cold_B_row_M_plus_S"], expected_proxy,
                            rel_tol=1e-12)
        print(f"r={r} {arm}: D={len(found)}, probes={probes}, verified={hits}, transcript exact")


def main():
    for name, expected in PINS.items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    manifest = json.loads((HERE/"SEEDS.json").read_text())
    rows = [json.loads(line) for line in (HERE/"raw.jsonl").read_text().splitlines()]
    assert len(rows) == len(manifest["cells"]) == 3
    for spec, measured in zip(manifest["cells"], rows):
        replay_cell(spec, measured)
    assert sum(1 for x in range(127) if (x*x*x+2*x+3) % 127 == 0) >= 1
    print("PASS: independent pair sums, target/blind inputs, all lookups and six-point witnesses")


if __name__ == "__main__":
    main()
