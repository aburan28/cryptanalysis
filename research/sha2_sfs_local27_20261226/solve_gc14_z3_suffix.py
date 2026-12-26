#!/usr/bin/env python3
"""Exact SHA-256 bit-vector screen after removing four shared prefix rounds."""

import json
import resource
import sys
import time
from pathlib import Path

import z3

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sha256-38step-verification-20261130"))
from sha256_reduced import F, K, selftest as sha256_selftest

DELTA = 0x27F42515
MASK = (1 << 32) - 1
BV = lambda x: z3.BitVecVal(x, 32)


def trace(h, w, n, start=0):
    a, b, c, d, e, f, g, hh = h
    out = []
    for t in range(start, n):
        s1 = z3.RotateRight(e, 6) ^ z3.RotateRight(e, 11) ^ z3.RotateRight(e, 25)
        ch = (e & f) ^ (~e & g)
        t1 = hh + s1 + ch + BV(K[t]) + w[t]
        s0 = z3.RotateRight(a, 2) ^ z3.RotateRight(a, 13) ^ z3.RotateRight(a, 22)
        maj = (a & b) ^ (a & c) ^ (b & c)
        t2 = s0 + maj
        a, b, c, d, e, f, g, hh = t1 + t2, a, b, c, d + t1, e, f, g
        out.append((a, b, c, d, e, f, g, hh))
    return out


def rotr(x, n):
    return ((x >> n) | (x << (32 - n))) & MASK


def invert_zero_prefix(state):
    """Invert rounds 3..0 with W0..3=0 to recover the shared chaining state."""
    a, b, c, d, e, f, g, hh = state
    for t in range(3, -1, -1):
        aa, bb, cc = b, c, d
        ee, ff, gg = f, g, hh
        s0 = rotr(aa, 2) ^ rotr(aa, 13) ^ rotr(aa, 22)
        maj = (aa & bb) ^ (aa & cc) ^ (bb & cc)
        t1 = (a - s0 - maj) & MASK
        dd = (e - t1) & MASK
        s1 = rotr(ee, 6) ^ rotr(ee, 11) ^ rotr(ee, 25)
        ch = (ee & ff) ^ (~ee & gg)
        hh0 = (t1 - s1 - ch - K[t]) & MASK
        a, b, c, d, e, f, g, hh = aa, bb, cc, dd, ee, ff, gg, hh0
    return [a, b, c, d, e, f, g, hh]


def words(hexstr):
    return [int(hexstr[i:i + 8], 16) for i in range(0, len(hexstr), 8)]


def test_encoding():
    sha256_selftest()
    sample = json.loads((Path(__file__).parent / "runs/gc14_mod/stdout.jsonl").read_text().splitlines()[0])["pair"]
    h = words(sample["chaining1"])
    m1, m2 = words(sample["m1"]), words(sample["m2"])
    assert m1 != m2 and F(h, m1, 9) == F(h, m2, 9)
    for msg in (m1, m2):
        state = trace([BV(x) for x in h], [BV(x) for x in msg], 9)[-1]
        got = [z3.simplify(x).as_long() for x in state]
        assert [(x + y) & MASK for x, y in zip(got, h)] == F(h, msg, 9)
    after4 = [z3.simplify(x).as_long() for x in trace([BV(x) for x in h], [BV(x) for x in m1], 4)[-1]]
    assert invert_zero_prefix([z3.simplify(x).as_long() for x in trace([BV(x) for x in h], [BV(0)] * 16, 4)[-1]]) == h
    suffix = trace([BV(x) for x in after4], [BV(x) for x in m1], 9, start=4)[-1]
    full = trace([BV(x) for x in h], [BV(x) for x in m1], 9)[-1]
    assert [z3.simplify(x).as_long() for x in suffix] == [z3.simplify(x).as_long() for x in full]
    zero_prefix_message = [0] * 4 + m1[4:]
    zero_after4 = trace([BV(x) for x in h], [BV(x) for x in zero_prefix_message], 4)[-1]
    zero_after4 = [z3.simplify(x).as_long() for x in zero_after4]
    zero_suffix = trace([BV(x) for x in zero_after4], [BV(x) for x in zero_prefix_message], 9, start=4)[-1]
    zero_full = trace([BV(x) for x in h], [BV(x) for x in zero_prefix_message], 9)[-1]
    assert [z3.simplify(x).as_long() for x in zero_suffix] == [z3.simplify(x).as_long() for x in zero_full]
    return {"positive_9": "direct-and-bitvector-verified", "source": "runs/gc14_mod/stdout.jsonl"}


def main():
    control = test_encoding()
    print(json.dumps({"kind": "control", "result": control, "z3": z3.get_version_string()}), flush=True)
    q = [z3.BitVec(f"q{i}", 32) for i in range(8)]
    m1 = [BV(0)] * 16
    for t in range(5, 12):
        m1[t] = z3.BitVec(f"w{t}", 32)
    for t in (12, 13):
        m1[t] = z3.BitVec(f"w{t}", 32)
    m2 = list(m1)
    m2[4] = BV(DELTA)
    for t in (12, 13):
        m2[t] = m1[t] - BV(DELTA)
    x, y = trace(q, m1, 14, start=4), trace(q, m2, 14, start=4)
    s = z3.Solver()
    s.set("timeout", 120000)
    s.set("random_seed", 1)
    for t in range(4, 14):
        if t not in (4, 5):
            s.add(x[t - 4][0] == y[t - 4][0])
        if t not in range(4, 10):
            s.add(x[t - 4][4] == y[t - 4][4])
    s.add(y[5 - 4][0] == x[5 - 4][0] + BV(DELTA))
    s.add(y[9 - 4][4] == x[9 - 4][4] + BV(DELTA))
    started = time.monotonic()
    result = s.check()
    record = {"kind": "target_14_z3", "result": str(result), "seconds": time.monotonic() - started,
              "maxrss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              "reason_unknown": s.reason_unknown() if result == z3.unknown else None,
              "z3": z3.get_version_string(), "timeout_ms": 120000, "random_seed": 1,
              "support": [4, 12, 13], "delta": DELTA, "start_round": 4}
    if result == z3.sat:
        model = s.model()
        value = lambda v: model.eval(v, model_completion=True).as_long()
        qv, u, v = [value(z) for z in q], [value(z) for z in m1], [value(z) for z in m2]
        hv = invert_zero_prefix(qv)
        record["pair"] = {"h": hv, "m1": u, "m2": v}
        record["checks"] = {"collision_14": F(hv, u, 14) == F(hv, v, 14),
                            "collision_27": F(hv, u, 27) == F(hv, v, 27),
                            "divergence_28": F(hv, u, 28) != F(hv, v, 28)}
    print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
