#!/usr/bin/env python3
"""Independent zero-base schedule check for the shifted delta-one route."""
import json

MASK = 0xffffffff

def rotr(x, n):
    return ((x >> n) | (x << (32 - n))) & MASK

def s0(x):
    return rotr(x, 7) ^ rotr(x, 18) ^ (x >> 3)

def s1(x):
    return rotr(x, 17) ^ rotr(x, 19) ^ (x >> 10)

def expand(m):
    w = list(m)
    for t in range(16, 27):
        w.append((w[t-16] + s0(w[t-15]) + w[t-7] + s1(w[t-2])) & MASK)
    return w

m1 = [0] * 16
m2 = list(m1)
m2[3] = 1
m2[11] = (-s0(1)) & MASK
m2[12] = MASK
w1, w2 = expand(m1), expand(m2)
row = {'delta': 1, 'sigma0_delta': s0(1), 'd11': m2[11], 'd12': m2[12],
       'equal_13_through_25': all(w1[t] == w2[t] for t in range(13, 26)),
       'different_26': w1[26] != w2[26], 'd26': (w2[26] - w1[26]) & MASK}
print(json.dumps(row, sort_keys=True))
assert row['equal_13_through_25'] and row['different_26']
