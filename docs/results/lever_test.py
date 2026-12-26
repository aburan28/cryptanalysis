"""Empirical test of the load-bearing step in the one-lever ceiling argument.

Claim under test: perturbing lever W[j] injects a state difference that needs
correction words at j+1..j+4, so a lever is usable only while j+4 <= 15.

Method: start from a VERIFIED R=19 collision (both copies identical in state
from step 12 on). Perturb W2[j] by a nonzero delta', then re-run BMM from
step j+1 using only words j+1..15, and report the residual state difference.
If the claim holds, j <= 11 should restore the state (residual 0) and j >= 12
should not, with the shortfall growing as j grows.
"""
import json, sys

M = 0xFFFFFFFF
rotr = lambda x, n: ((x >> n) | (x << (32 - n))) & M
S0 = lambda x: rotr(x,2) ^ rotr(x,13) ^ rotr(x,22)
S1 = lambda x: rotr(x,6) ^ rotr(x,11) ^ rotr(x,25)
Ch = lambda e,f,g: (e & f) ^ (~e & g) & M
Maj = lambda a,b,c: (a & b) ^ (a & c) ^ (b & c)
IV = [0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]
K = [0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
     0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174]

def step(st, t, w):
    a,b,c,d,e,f,g,h = st
    t1 = (h + S1(e) + Ch(e,f,g) + K[t] + w) & M
    t2 = (S0(a) + Maj(a,b,c)) & M
    return [(t1+t2)&M, a, b, c, (d+t1)&M, e, f, g]

def bmm_word(st, t, target_a):
    """The word that forces a[t] = target_a, i.e. one linear condition."""
    a,b,c,d,e,f,g,h = st
    t2 = (S0(a) + Maj(a,b,c)) & M
    t1 = (target_a - t2) & M
    return (t1 - h - S1(e) - Ch(e,f,g) - K[t]) & M

def run(m, upto=16):
    st, hist = list(IV), [list(IV)]
    for t in range(upto):
        st = step(st, t, m[t]);  hist.append(list(st))
    return hist

d,_ = json.JSONDecoder().raw_decode(open('r19_pair.json').read())
m1 = [int(x,16) for x in d['m1']][:16]

h1 = run(m1)
print("baseline: copy-1 trajectory over the 16 free words\n")
print("  j   perturb W[j]  words left (j+1..15)  residual |da|+|de| after step 15")
print("  --  ------------  --------------------  --------------------------------")
for j in range(6, 16):
    m2 = list(m1)
    m2[j] = (m2[j] + 0x1234567) & M          # an arbitrary nonzero lever perturbation
    st = [list(h1[j])][0]                      # state entering step j (identical in both)
    st2 = step(list(st), j, m2[j])
    # BMM over every remaining free word: force a[t] onto copy 1's a[t]
    for t in range(j+1, 16):
        w = bmm_word(st2, t, h1[t+1][0])
        m2[t] = w
        st2 = step(st2, t, w)
    da = st2[0] ^ h1[16][0]
    de = st2[4] ^ h1[16][4]
    # full 8-register residual is what matters for a collision
    resid = sum(bin(x ^ y).count('1') for x, y in zip(st2, h1[16]))
    print(f"  {j:2d}  0x{m2[j]:08x}    {16-(j+1):2d}                    {resid:3d} bits"
          f"   {'RESTORED' if resid==0 else ''}")
print("\nPrediction: residual 0 for j <= 11, non-zero for j >= 12.")
