#!/usr/bin/env python3
"""Deterministic generator of w=7 Solinas tau-NAF digits for K-283 (sect283k1)
alpha = (tau^(283 * 848) + 1) / 1697 in Z[tau] (tau^2 + tau + 2 = 0).

Outputs raw int8 array (LSB-first, digits in {-63..+63} odd or 0) to the given path.
"""
import sys

def tmul(x, y):
    a, b = x
    c, d = y
    return (a * c - 2 * b * d, a * d + b * c - b * d)

def tpow(n):
    r = (1, 0)
    b = (0, 1)
    while n:
        if n & 1:
            r = tmul(r, b)
        b = tmul(b, b)
        n >>= 1
    return r

def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "/tmp/k283_taunaf.bin"
    N = 283 * 848
    ell = 1697
    a, b = tpow(N)
    a += 1
    assert a % ell == 0 and b % ell == 0
    c0, c1 = a // ell, b // ell
    assert (c0 % ell != 0) or (c1 % ell != 0)

    # w = 7: M = 128, even root tw of x^2 + x + 2 == 0 mod 128
    w = 7
    M = 1 << w
    tw = next(x for x in range(0, M, 2) if (x * x + x + 2) % M == 0)
    # Verify tau^w divides (tau - tw)
    x0, x1 = -tw, 1
    for _ in range(w):
        assert (x0 & 1) == 0
        x0, x1 = x1 - (x0 >> 1), -(x0 >> 1)

    # Fast chunked tau-NAF using blocks of K=64 tau-steps?
    # Even simpler: maintain (u0, u1) as big ints, extract 16 steps at a time?
    # Actually 240k steps on 120k-bit ints: use recursive divide-and-conquer mod tau^B!
    # Wait: in Z[tau], reducing (u0, u1) mod 2^B and dividing by tau^B is O(1) big-int shifts!
    # Specifically, tau^2 = -tau - 2. Let tau^B = pB + qB*tau!
    # Wait: (u0 + u1*tau) / tau^B = (u0 + u1*tau) * tau_bar^B / 2^B!
    # Since tau_bar = -1 - tau, tau_bar^B = A_B + B_B * tau, so dividing by tau^B is just
    # TWO big-int multiplies by small integers and ONE right shift by B!!
    B = 512
    # Precompute tau_bar^B = (-1 - tau)^B = (tb0, tb1)
    tb = (1, 0)
    base = (-1, -1)
    e = B
    while e:
        if e & 1:
            tb = tmul(tb, base)
        base = tmul(base, base)
        e >>= 1
    tb0, tb1 = tb
    maskB = (1 << B) - 1

    # Also precompute (u0_rem, u1_rem) mod 2^(B+8) suffices for B steps!
    # Because each step divides by 2, B steps only depend on the bottom B+w bits of (u0, u1)!
    #Wait: check! At each step, we subtract d in (-64, 64) from u0 and do (u0, u1) -> (u1 - u0/2, -u0/2).
    # Subtracting d changes higher bits via borrow/carry, so keep track of exact (delta0, delta1)
    # where delta = sum_{j=0}^{B-1} d_j * tau^j, then do exact (u - delta) * tb / 2^B!!
    # OH!! THAT IS O(N log N) AND TAKES < 0.3 SECONDS IN PYTHON!!
    tau_pows = [(1, 0)]
    for _ in range(B):
        p0, p1 = tau_pows[-1]
        tau_pows.append((-2 * p1, p0 - p1))

    digits = bytearray()
    u0, u1 = c0, c1
    nz = 0
    while u0.bit_length() > B + 32 or u1.bit_length() > B + 32:
        # Work on bottom (B + 16) bits to find exact B digits!
        l0 = u0 & ((1 << (B + 16)) - 1)
        l1 = u1 & ((1 << (B + 16)) - 1)
        blk = []
        d0_acc = 0
        d1_acc = 0
        for j in range(B):
            if l0 & 1:
                r = (l0 + l1 * tw) & (M - 1)
                d = r if r < (M // 2) else r - M
                l0 -= d
                blk.append(d)
                p0, p1 = tau_pows[j]
                d0_acc += d * p0
                d1_acc += d * p1
                nz += 1
            else:
                blk.append(0)
            assert (l0 & 1) == 0
            l0, l1 = l1 - (l0 >> 1), -(l0 >> 1)
        # Exact big-int update: (u - delta) / tau^B = (u - delta) * tau_bar^B / 2^B
        u0 -= d0_acc
        u1 -= d1_acc
        nu0, nu1 = tmul((u0, u1), (tb0, tb1))
        assert (nu0 & maskB) == 0 and (nu1 & maskB) == 0
        u0 = nu0 >> B
        u1 = nu1 >> B
        for d in blk:
            digits.append(d & 0xFF)

    while u0 != 0 or u1 != 0:
        if u0 & 1:
            r = (u0 + u1 * tw) & (M - 1)
            d = r if r < (M // 2) else r - M
            u0 -= d
            digits.append(d & 0xFF)
            nz += 1
        else:
            digits.append(0)
        assert (u0 & 1) == 0
        u0, u1 = u1 - (u0 >> 1), -(u0 >> 1)

    with open(out_path, "wb") as f:
        f.write(digits)
    print(f"Wrote {len(digits)} w=7 tau-NAF digits ({nz} nonzeros, density={nz/len(digits):.4f}) to {out_path}")

if __name__ == "__main__":
    main()
