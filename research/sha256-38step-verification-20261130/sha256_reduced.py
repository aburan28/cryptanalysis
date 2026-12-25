#!/usr/bin/env python3
"""Step-reduced SHA-256 (FIPS 180-4), independent of any attack artifact.

F(H, M, r): r rounds of the SHA-256 compression function from chaining value H
on the 16-word block M, then the feed-forward. Byte-identical to the core of
verify_indep.py (PR #2209), which reproduced every collision in Zenodo 23066177.
"""

M32 = 0xffffffff
def rotr(x, n): return ((x >> n) | (x << (32 - n))) & M32

# Standard SHA-256 round constants (FIPS 180-4, first 32 bits of cube roots of first 64 primes)
K = [
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2]
IV = [0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]

def F(H, M, r):
    """r-step SHA-256 compression: run r rounds from chaining value H on block M (16 words), add feed-forward."""
    assert len(H) == 8 and len(M) == 16 and 1 <= r <= 64
    w = list(M)
    for t in range(16, r):
        s0 = rotr(w[t-15],7) ^ rotr(w[t-15],18) ^ (w[t-15] >> 3)
        s1 = rotr(w[t-2],17) ^ rotr(w[t-2],19) ^ (w[t-2] >> 10)
        w.append((w[t-16] + s0 + w[t-7] + s1) & M32)
    a,b,c,d,e,f,g,h = H
    for t in range(r):
        S1 = rotr(e,6) ^ rotr(e,11) ^ rotr(e,25)
        ch = (e & f) ^ (~e & M32 & g)
        t1 = (h + S1 + ch + K[t] + w[t]) & M32
        S0 = rotr(a,2) ^ rotr(a,13) ^ rotr(a,22)
        maj = (a & b) ^ (a & c) ^ (b & c)
        t2 = (S0 + maj) & M32
        h,g,f,e,d,c,b,a = g,f,e,(d+t1)&M32,c,b,a,(t1+t2)&M32
    return [(x+y) & M32 for x,y in zip([a,b,c,d,e,f,g,h], H)]

def sha256_full_bytes(msg: bytes):
    """Standard full 64-step SHA-256 over bytes, to self-test F(.,.,64)."""
    ml = len(msg) * 8
    msg = msg + b'\x80'
    while len(msg) % 64 != 56: msg += b'\x00'
    msg += ml.to_bytes(8, 'big')
    H = list(IV)
    for off in range(0, len(msg), 64):
        blk = [int.from_bytes(msg[off+4*i:off+4*i+4],'big') for i in range(16)]
        H = F(H, blk, 64)
    return ''.join('%08x' % x for x in H)


def selftest():
    """Full 64-step F must reproduce the published SHA-256 test vectors."""
    assert sha256_full_bytes(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    assert sha256_full_bytes(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
