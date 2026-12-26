#!/usr/bin/env python3
"""Exact SHA-256 bit-vector screen for the frozen {4,12,13} 14-step path."""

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
        out.append((a, b, c, d, e, f, g, hh))
    return out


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
    return {"positive_9": "direct-and-bitvector-verified", "source": "runs/gc14_mod/stdout.jsonl"}


def main():
    control = test_encoding()
    print(json.dumps({"kind": "control", "result": control, "z3": z3.get_version_string()}), flush=True)
    h = [z3.BitVec(f"h{i}", 32) for i in range(8)]
    m1 = [BV(0)] * 16
    for t in range(5, 12):
        m1[t] = z3.BitVec(f"w{t}", 32)
    for t in (12, 13):
        m1[t] = z3.BitVec(f"w{t}", 32)
    m2 = list(m1)
    m2[4] = BV(DELTA)
    for t in (12, 13):
        m2[t] = m1[t] - BV(DELTA)
    x, y = trace(h, m1, 14), trace(h, m2, 14)
    s = z3.Solver()
    s.set("timeout", 120000)
    s.set("random_seed", 1)
    for t in range(14):
        if t not in (4, 5):
            s.add(x[t][0] == y[t][0])
        if t not in range(4, 10):
            s.add(x[t][4] == y[t][4])
    s.add(y[5][0] == x[5][0] + BV(DELTA))
    s.add(y[9][4] == x[9][4] + BV(DELTA))
    started = time.monotonic()
    result = s.check()
    record = {"kind": "target_14_z3", "result": str(result), "seconds": time.monotonic() - started,
              "maxrss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              "reason_unknown": s.reason_unknown() if result == z3.unknown else None,
              "z3": z3.get_version_string(), "timeout_ms": 120000, "random_seed": 1,
              "support": [4, 12, 13], "delta": DELTA}
    if result == z3.sat:
        model = s.model()
        value = lambda v: model.eval(v, model_completion=True).as_long()
        hv, u, v = [value(z) for z in h], [value(z) for z in m1], [value(z) for z in m2]
        record["pair"] = {"h": hv, "m1": u, "m2": v}
        record["checks"] = {"collision_14": F(hv, u, 14) == F(hv, v, 14),
                            "collision_27": F(hv, u, 27) == F(hv, v, 27),
                            "divergence_28": F(hv, u, 28) != F(hv, v, 28)}
    print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
