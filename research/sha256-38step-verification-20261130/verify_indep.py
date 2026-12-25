#!/usr/bin/env python3
# Independent verifier for step-reduced SHA-256 collisions.
# My own FIPS 180-4 implementation; does NOT import or call the artifact's code.
# Usage: python3 -I verify_indep.py <artifact_root>
import sys, os, re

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

def words(s): return [int(t,16) for t in s.split()]

# ---------- SELF-TEST: validate my F against the published SHA-256("abc") ----------
abc = sha256_full_bytes(b"abc")
EXPECT = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
assert abc == EXPECT, f"SELFTEST FAILED: {abc}"
assert sha256_full_bytes(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
print("[selftest] my F(.,.,64) reproduces NIST SHA-256('abc') and SHA-256(''):  OK")

root = sys.argv[1]
def P(*p): return os.path.join(root, *p)

# ---------- Derive 38-step message difference Delta from char38.txt (W column) ----------
DIFF_SYMS = set("xun+-")   # bit differs between the two executions
EQ_SYMS   = set("=01AaBbCcDdEe")  # value/equality conditions, no difference
def delta_from_char(path, r):
    dW = [0]*16
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) < 4: continue          # rows with only A,E (t<0) or blank
            try: t = int(tok[0])
            except ValueError: continue
            if not (0 <= t <= 15): continue
            Wfield = tok[3]
            if len(Wfield) != 32: continue
            m = 0
            for i,ch in enumerate(Wfield):
                if ch in DIFF_SYMS: m |= (1 << (31 - i))
                elif ch in EQ_SYMS: pass
                else: raise SystemExit(f"unknown symbol {ch!r} in {path} t={t}")
            dW[t] = m
    return dW

D38_char = delta_from_char(P("code/chars/char38.txt"), 38)

# Delta independently from published LZL26 Table 5 (M xor M')
t5 = {}
for line in open(P("data/published/lzl26_table5.txt")):
    if line.startswith(("CV","M'","M ","M\t","hash")) or re.match(r"^(CV|M|M'|hash)\b", line):
        k = line.split(None,1)[0]; t5[k] = words(line.split(None,1)[1])
D38_pub = [a ^ b for a,b in zip(t5["M"], t5["M'"])]

print("\n[Delta38] from char38.txt :", " ".join("%08x"%x for x in D38_char))
print("[Delta38] from LZL26 Tbl5 :", " ".join("%08x"%x for x in D38_pub))
assert D38_char == D38_pub, "Delta38 mismatch between characteristic file and published pair!"
print("[Delta38] two independent derivations AGREE:  OK")
D38 = D38_char

def parse_table(path, keys=("CV","M","M'","M0","M1","M1'","hash")):
    d = {}
    for line in open(path):
        if line.startswith("#") or not line.strip(): continue
        parts = line.split(None, 1)
        if len(parts) == 2 and parts[0] in keys:
            d[parts[0]] = words(parts[1])
    return d

D39_char = delta_from_char(P("code/chars/char39.txt"), 39)
t23 = parse_table(P("data/published/lzl26_table23.txt"))
D39_pub = [a ^ b for a,b in zip(t23["M"], t23["M'"])]
print("\n[Delta39] from char39.txt :", " ".join("%08x"%x for x in D39_char))
print("[Delta39] from LZL26 Tbl23:", " ".join("%08x"%x for x in D39_pub))
assert D39_char == D39_pub, "Delta39 mismatch!"
print("[Delta39] two independent derivations AGREE:  OK")
D39 = D39_char

# ================= PART 1: 18 from-IV 36-step collisions =================
print("\n" + "="*72)
print("PART 1 — from-IV 36-step SHA-256 collisions (data/s36/collisions36.txt)")
print("="*72)
recs = []
cur = {}
for line in open(P("data/s36/collisions36.txt")):
    line = line.rstrip()
    if line.startswith("#"):
        if cur: recs.append(cur)
        cur = {"tag": line}
        continue
    mm = re.match(r"^(M0|M1p|M1|H1|hash)\s+(.*)$", line)
    if mm: cur[mm.group(1)] = words(mm.group(2))
if cur: recs.append(cur)
print(f"records parsed: {len(recs)}")
ok = 0
for i, r in enumerate(recs, 1):
    M0,M1,M1p,H1,hsh = r["M0"],r["M1"],r["M1p"],r["H1"],r["hash"]
    assert all(len(x)==16 for x in (M0,M1,M1p)) and len(H1)==8 and len(hsh)==8
    H1c  = F(IV, M0, 36)
    hA   = F(H1c, M1, 36)
    hB   = F(H1c, M1p, 36)
    cond = (H1c==H1) and (hA==hB==hsh) and (M1!=M1p)
    ok += cond
    if i<=2 or not cond:
        print(f"  rec{i:2d}: H1 match={H1c==H1}  hashA==hashB=={hA==hB}  ==printed={hA==hsh}  M1!=M1p={M1!=M1p}  -> {'OK' if cond else 'FAIL'}")
print(f"  ... {ok}/{len(recs)} from-IV 36-step collisions VERIFIED under my independent F(.,.,36)")

# End-to-end: full padded 3-block digest of the two 128-byte messages of record 1
r1 = recs[0]
PAD = [0x80000000,0,0,0,0,0,0,0,0,0,0,0,0,0,0x00000000,0x00000400]  # padding block for a 1024-bit msg
H1 = F(IV, r1["M0"], 36)
d_a = F(F(H1, r1["M1"],  36), PAD, 36)
d_b = F(F(H1, r1["M1p"], 36), PAD, 36)
dig_a = ''.join('%08x'%x for x in d_a)
dig_b = ''.join('%08x'%x for x in d_b)
README_DIGEST = "c0f6f72d8fb52cb177f85f356959eae26cae49e443f3acfd17290b125effc502"
print(f"\n  rec1 full 3-block (padded) 36-step digest of M0||M1 : {dig_a}")
print(f"  rec1 full 3-block (padded) 36-step digest of M0||M1': {dig_b}")
print(f"  equal to each other: {dig_a==dig_b} ; equal to README digest c0f6f72d...: {dig_a==README_DIGEST}")

# Negative control: the SAME two 128-byte messages do NOT collide under full 64-step SHA-256
import struct
def bytes_of(blocks):
    return b''.join(struct.pack('>I', w) for blk in blocks for w in blk)
msgA = bytes_of([r1["M0"], r1["M1"]])
msgB = bytes_of([r1["M0"], r1["M1p"]])
fa, fb = sha256_full_bytes(msgA), sha256_full_bytes(msgB)
print(f"\n  negative control (FULL 64-step SHA-256 of the same 128-byte messages):")
print(f"    full(M0||M1 ) = {fa}")
print(f"    full(M0||M1') = {fb}")
print(f"    full-SHA-256 collides: {fa==fb}  (expected False -> step-reduced only)")

# Bonus: independently verify LZL26 Table 2 published 36-step from-IV collision
tb2 = parse_table(P("data/published/lzl26_table2.txt"))
H1b = F(IV, tb2["M0"], 36)
mkey = "M1'"
h2a = F(H1b, tb2["M1"], 36); h2b = F(H1b, tb2[mkey], 36)
tb2_ok = (h2a == h2b == tb2['hash']) and (tb2['M1'] != tb2[mkey])
print(f"\n  [prior art] LZL26 Table 2 36-step from-IV collision verifies: {tb2_ok}")

# ================= PART 2: semi-free-start 38- and 39-step collisions =================
def verify_sfs(path, r, D, label):
    n=ok=0
    xor_delta = [i for i,x in enumerate(D) if x]
    for line in open(path):
        line=line.strip()
        if not line.startswith("COLL"): continue
        vals = words(line[5:])
        assert len(vals)==24, f"bad COLL line len {len(vals)}"
        H, Mw = vals[:8], vals[8:24]
        Mp = [m ^ D[i] for i,m in enumerate(Mw)]
        n += 1
        if F(H, Mw, r) == F(H, Mp, r) and Mw != Mp: ok += 1
    print(f"  {label}: {ok}/{n} SFS collisions F_{r}(H,M)=F_{r}(H,M^Delta) VERIFIED  (Delta on words {xor_delta})")
    return ok,n

print("\n" + "="*72)
print("PART 2 — semi-free-start (SFS) step-reduced collisions")
print("="*72)
# prior art first
print("  [prior art] LZL26 Table 5  38-step SFS:",
      "VERIFIED" if F(t5["CV"],t5["M"],38)==F(t5["CV"],t5["M'"],38)==t5["hash"] and t5["M"]!=t5["M'"] else "FAIL")
print("  [prior art] LZL26 Table 23 39-step SFS:",
      "VERIFIED" if F(t23["CV"],t23["M"],39)==F(t23["CV"],t23["M'"],39)==t23["hash"] and t23["M"]!=t23["M'"] else "FAIL")
verify_sfs(P("data/s38/sfs_collisions.txt"), 38, D38, "this work s38")
verify_sfs(P("data/s39/sfs_collisions.txt"), 39, D39, "this work s39")
print("\nDONE.")
