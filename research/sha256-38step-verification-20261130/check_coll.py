#!/usr/bin/env python3
"""Check a two-block step-reduced SHA-256 collision from the standard IV.

Usage:
  python3 -I check_coll.py <steps> "<M0 hex>" "<M1 hex>" "<M1' hex>"
  python3 -I check_coll.py --selftest

Each block is 16 big-endian 32-bit words (128 hex characters; spaces and other
separators are ignored). The two messages are M0||M1 and M0||M1' (128 bytes each);
the padding block is identical for both, so a collision of the two-block chaining
value is a collision of the r-step hash. Exit status: 0 collision, 1 not a
collision, 2 bad input or failed self-test.
"""
import importlib.util
import os
import re
import sys

_spec = importlib.util.spec_from_file_location(
    "sha256_reduced", os.path.join(os.path.dirname(os.path.abspath(__file__)), "sha256_reduced.py"))
sr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sr)

PAD_128 = [0x80000000] + [0] * 14 + [128 * 8]  # padding block of a 128-byte message


def parse_block(s):
    h = re.sub(r"[^0-9a-fA-F]", "", s)
    if len(h) != 128:
        raise ValueError(f"a block must be 128 hex characters, got {len(h)}")
    return [int(h[i:i + 8], 16) for i in range(0, 128, 8)]


def hx(w):
    return " ".join("%08x" % x for x in w)


def check(r, M0, M1, M1p, out=print):
    H1 = sr.F(sr.IV, M0, r)
    A, B = sr.F(H1, M1, r), sr.F(H1, M1p, r)
    dA, dB = sr.F(A, PAD_128, r), sr.F(B, PAD_128, r)
    diff = [i for i in range(16) if M1[i] != M1p[i]]
    nbytes = sum(((M1[i] ^ M1p[i]) >> s) & 0xff != 0 for i in range(16) for s in (0, 8, 16, 24))
    msg = lambda b: b"".join(w.to_bytes(4, "big") for w in M0 + b)
    fa, fb = sr.sha256_full_bytes(msg(M1)), sr.sha256_full_bytes(msg(M1p))
    ok = A == B and M1 != M1p
    out(f"steps={r}  H1=F(IV,M0)={hx(H1)}")
    out(f"differing words {diff} ({nbytes} bytes); XOR: " + " ".join(f"W{i}={M1[i] ^ M1p[i]:08x}" for i in diff))
    out(f"two-block chaining value equal: {A == B}   {hx(A)}")
    out(f"padded {r}-step digest equal:  {dA == dB}   {hx(dA)}")
    out(f"full 64-step SHA-256: {fa}")
    out(f"                      {fb}   (collide: {fa == fb})")
    out("VERDICT: " + ("COLLISION" if ok else "NOT A COLLISION"))
    return ok


# 36-step from-IV collision, record 1 of data/s36/collisions36.txt (Zenodo 23066177),
# independently verified in PR #2209; padded digest c0f6f72d...ffc502.
_KNOWN36 = (
    "5ab2a0b4 a7b96283 9daa1cfc 3076672b 8312a7e1 d8e11daf 70680ff1 168a512d "
    "b856a552 ecd21233 ad083251 d359a553 a7403572 eb1f287b 8243c772 fc7e786c",
    "5ae4d3ce 527c09b4 2247049d 16f68d2d fc19b66c dd28cbcb 0b6a5007 1edf19c4 "
    "1da105fc a3290316 79b82017 91059d10 97294bab 618ee49c a9c67ec3 856b8662",
    "5ae4d3ce 527c09b4 2247049d 16f68d2d fc19b66c fd28cbcb 0f2a5807 3edf19c4 "
    "1ca01576 a3210f16 79b82017 91059d10 97294bab 65ceec9c 89c67ec3 856b8662",
)


def selftest():
    sr.selftest()
    M0, M1, M1p = (parse_block(b) for b in _KNOWN36)
    quiet = lambda *_: None
    assert check(36, M0, M1, M1p, quiet), "positive control failed"
    H1 = sr.F(sr.IV, M0, 36)
    d = sr.F(sr.F(H1, M1, 36), PAD_128, 36)
    assert hx(d).replace(" ", "") == "c0f6f72d8fb52cb177f85f356959eae26cae49e443f3acfd17290b125effc502"
    assert not check(38, M0, M1, M1p, quiet), "negative control (wrong step count) passed"
    flipped = list(M1p); flipped[15] ^= 1
    assert not check(36, M0, M1, flipped, quiet), "negative control (flipped bit) passed"
    print("selftest OK: SHA-256 test vectors; 36-step known collision -> COLLISION; "
          "same pair at 38 steps and with one flipped bit -> NOT A COLLISION")


def main(argv):
    if argv == ["--selftest"]:
        selftest()
        return 0
    if len(argv) != 4:
        print(__doc__, file=sys.stderr)
        return 2
    try:
        r = int(argv[0])
        if not 16 <= r <= 64:
            raise ValueError("steps must be in 16..64")
        M0, M1, M1p = (parse_block(b) for b in argv[1:])
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    sr.selftest()
    return 0 if check(r, M0, M1, M1p) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
