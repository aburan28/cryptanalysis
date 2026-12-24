#!/usr/bin/env python3
"""Verify the R=19 f-collision mechanism and the R=20 obstruction.

Reads an R=19 collision witness produced by

    ca-icx sha2-prog-sat --r 19 --timeout 60 --seed <seed>

(the first JSON object on stdout) and checks, to the bit:

  1. the f-collision gives  s0(W2[3]) - s0(W1[3]) == delta
  2. BMM's word-11 correction is exactly -delta
  3. therefore dW[18] == dW[11] + s0diff(W[3]) == 0
  4. W[16], W[17] depend on no differing word (zero by construction)
  5. dW[19] == s0diff(W[4]) + delta, which is the R=20 obstruction

Usage:  python3 r19_mechanism_check.py <witness.json> [...]
Exit status is non-zero if any check fails.
"""
import json
import sys

M = 0xFFFFFFFF
rotr = lambda x, n: ((x >> n) | (x << (32 - n))) & M
s0 = lambda x: rotr(x, 7) ^ rotr(x, 18) ^ (x >> 3)
s1 = lambda x: rotr(x, 17) ^ rotr(x, 19) ^ (x >> 10)

# Each expanded word's four source indices: W[t] = s1(W[t-2]) + W[t-7] + s0(W[t-15]) + W[t-16]
deps = lambda t: [t - 2, t - 7, t - 15, t - 16]


def expand(m, r):
    w = list(m[:16])
    for t in range(16, r):
        w.append((s1(w[t - 2]) + w[t - 7] + s0(w[t - 15]) + w[t - 16]) & M)
    return w


def check(path):
    d, _ = json.JSONDecoder().raw_decode(open(path).read())
    if d.get("status") != "SAT":
        print(f"{path}: not a collision witness (status={d.get('status')})")
        return False
    m1 = [int(x, 16) for x in d["m1"]][:16]
    m2 = [int(x, 16) for x in d["m2"]][:16]
    w1, w2 = expand(m1, 20), expand(m2, 20)
    dw = lambda t: (w2[t] - w1[t]) & M
    delta = (m2[3] - m1[3]) & M
    neg = (-delta) & M
    differ = {t for t in range(16) if w1[t] != w2[t]}

    ok = True
    ok &= (s0(m2[3]) - s0(m1[3])) & M == delta          # 1
    ok &= dw(11) == neg                                  # 2
    ok &= (dw(11) + delta) & M == dw(18) == 0            # 3
    ok &= not (set(deps(16)) & differ)                    # 4
    ok &= not (set(deps(17)) & differ)
    s0d4 = (s0(w2[4]) - s0(w1[4])) & M
    ok &= (s0d4 + delta) & M == dw(19)                   # 5

    print(
        f"{path}: delta=0x{delta:08x} dW[11]=0x{dw(11):08x} "
        f"dW[16..18]={dw(16):x},{dw(17):x},{dw(18):x} dW[19]=0x{dw(19):08x} "
        f"-> {'PASS' if ok else 'FAIL'}"
    )
    return bool(ok)


if __name__ == "__main__":
    paths = sys.argv[1:]
    if not paths:
        sys.exit(__doc__)
    sys.exit(0 if all([check(p) for p in paths]) else 1)
