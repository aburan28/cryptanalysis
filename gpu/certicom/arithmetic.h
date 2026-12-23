// Full-width reference arithmetic shared by CUDA, Metal and host emulation.
// Five little-endian 32-bit limbs hold the complete 131-bit fields AND tags.
// No floating point, native 128-bit integers, truncated point keys or folding.
#ifndef CERTICOM_ARITHMETIC_H
#define CERTICOM_ARITHMETIC_H
#if defined(__CUDACC__)
#    define CC_HD __host__ __device__ inline
#else
#    define CC_HD inline
#endif
typedef unsigned int cc_u32;
typedef unsigned long long cc_u64;
struct CcInteger {
    cc_u32 v[5];
};
struct CcPoint {
    CcInteger x, y;
    cc_u32 infinity;
};
struct CcCurve {
    cc_u32 binary;
    CcInteger modulus, a, b, order;
    CcPoint generator, target;
};
struct CcWalk {
    CcPoint point;
    CcInteger a, b;
};
struct CcRho {
    CcWalk tortoise, hare;
    cc_u32 iterations_lo, iterations_hi, collision;
};

CC_HD CcInteger cc_zero()
{
    CcInteger r = {{0, 0, 0, 0, 0}};
    return r;
}
CC_HD CcInteger cc_one()
{
    CcInteger r = {{1, 0, 0, 0, 0}};
    return r;
}
CC_HD bool cc_eq(CcInteger a, CcInteger b)
{
    cc_u32 diff = 0;
    for (int i = 0; i < 5; ++i) diff |= a.v[i] ^ b.v[i];
    return diff == 0;
}
CC_HD bool cc_is_zero(CcInteger a) { return cc_eq(a, cc_zero()); }
CC_HD int cc_cmp(CcInteger a, CcInteger b)
{
    for (int i = 4; i >= 0; --i)
        if (a.v[i] != b.v[i]) return a.v[i] > b.v[i] ? 1 : -1;
    return 0;
}
CC_HD CcInteger cc_xor(CcInteger a, CcInteger b)
{
    for (int i = 0; i < 5; ++i) a.v[i] ^= b.v[i];
    return a;
}
// Callers keep integer sums below 2^132, so the 160-bit container cannot wrap.
CC_HD CcInteger cc_add(CcInteger a, CcInteger b)
{
    CcInteger r;
    cc_u32 carry = 0;
    for (int i = 0; i < 5; ++i) {
        cc_u32 s = a.v[i] + b.v[i], t = s + carry;
        carry = (s < a.v[i]) | (t < s);
        r.v[i] = t;
    }
    return r;
}
CC_HD CcInteger cc_sub(CcInteger a, CcInteger b)
{
    CcInteger r;
    cc_u32 borrow = 0;
    for (int i = 0; i < 5; ++i) {
        cc_u32 d = a.v[i] - b.v[i], t = d - borrow;
        borrow = (a.v[i] < b.v[i]) | (d < borrow);
        r.v[i] = t;
    }
    return r;
}
CC_HD CcInteger cc_shl(CcInteger a)
{
    for (int i = 4; i > 0; --i) a.v[i] = (a.v[i] << 1) | (a.v[i - 1] >> 31);
    a.v[0] <<= 1;
    return a;
}
CC_HD CcInteger cc_shr(CcInteger a)
{
    for (int i = 0; i < 4; ++i) a.v[i] = (a.v[i] >> 1) | (a.v[i + 1] << 31);
    a.v[4] >>= 1;
    return a;
}
// Temporary three-64-bit-limb view used by the integer inversion loop.
struct CcWide3 {
    cc_u64 v[3];
};
CC_HD CcWide3 cc_w3_from(CcInteger a)
{
    CcWide3 r;
    r.v[0] = (cc_u64)a.v[0] | ((cc_u64)a.v[1] << 32);
    r.v[1] = (cc_u64)a.v[2] | ((cc_u64)a.v[3] << 32);
    r.v[2] = (cc_u64)a.v[4];
    return r;
}
CC_HD CcInteger cc_w3_to(CcWide3 a)
{
    CcInteger r;
    r.v[0] = (cc_u32)a.v[0];
    r.v[1] = (cc_u32)(a.v[0] >> 32);
    r.v[2] = (cc_u32)a.v[1];
    r.v[3] = (cc_u32)(a.v[1] >> 32);
    r.v[4] = (cc_u32)a.v[2];
    return r;
}
CC_HD bool cc_w3_one(CcWide3 a)
{
    return a.v[0] == 1 && a.v[1] == 0 && a.v[2] == 0;
}
CC_HD bool cc_w3_ge(CcWide3 a, CcWide3 b)
{
    if (a.v[2] != b.v[2]) return a.v[2] > b.v[2];
    if (a.v[1] != b.v[1]) return a.v[1] > b.v[1];
    return a.v[0] >= b.v[0];
}
CC_HD CcWide3 cc_w3_sub(CcWide3 a, CcWide3 b)
{
    CcWide3 r;
    cc_u64 d0 = a.v[0] - b.v[0];
    cc_u64 br = a.v[0] < b.v[0];
    cc_u64 s1 = a.v[1] - b.v[1];
    cc_u64 d1 = s1 - br;
    br = (a.v[1] < b.v[1]) | (s1 < br);
    r.v[0] = d0;
    r.v[1] = d1;
    r.v[2] = a.v[2] - b.v[2] - br;
    return r;
}
CC_HD CcWide3 cc_w3_shr(CcWide3 a)
{
    a.v[0] = (a.v[0] >> 1) | (a.v[1] << 63);
    a.v[1] = (a.v[1] >> 1) | (a.v[2] << 63);
    a.v[2] >>= 1;
    return a;
}
CC_HD CcWide3 cc_w3_halfmod(CcWide3 a, CcWide3 n)
{
    if (a.v[0] & 1) {
        cc_u64 old = a.v[0];
        a.v[0] = old + n.v[0];
        cc_u64 carry = a.v[0] < old;
        cc_u64 s1 = a.v[1] + n.v[1];
        cc_u64 c1 = s1 < a.v[1];
        cc_u64 s2 = s1 + carry;
        c1 |= s2 < s1;
        a.v[1] = s2;
        a.v[2] += n.v[2] + c1;
    }
    return cc_w3_shr(a);
}
CC_HD CcInteger cc_addmod(CcInteger a, CcInteger b, CcInteger n)
{
    CcInteger r = cc_add(a, b);
    return cc_cmp(r, n) >= 0 ? cc_sub(r, n) : r;
}
CC_HD CcInteger cc_submod(CcInteger a, CcInteger b, CcInteger n)
{
    return cc_cmp(a, b) >= 0 ? cc_sub(a, b) : cc_sub(n, cc_sub(b, a));
}
// 32x32->64-bit CIOS Montgomery multiplication (REDC with R = 2^160).
// Inputs must be reduced modulo n; n0 is -n^{-1} mod 2^32.
CC_HD CcInteger cc_mont_mul(CcInteger a, CcInteger b, CcInteger n, cc_u32 n0)
{
    cc_u32 t[7] = {0, 0, 0, 0, 0, 0, 0};
    for (int i = 0; i < 5; ++i) {
        cc_u64 carry = 0;
        for (int j = 0; j < 5; ++j) {
            cc_u64 uv = (cc_u64)a.v[j] * b.v[i] + t[j] + carry;
            t[j] = (cc_u32)uv;
            carry = uv >> 32;
        }
        cc_u64 uv = (cc_u64)t[5] + carry;
        t[5] = (cc_u32)uv;
        t[6] = (cc_u32)(uv >> 32);
        cc_u32 m = t[0] * n0;
        uv = (cc_u64)m * n.v[0] + t[0];
        carry = uv >> 32;
        for (int j = 1; j < 5; ++j) {
            uv = (cc_u64)m * n.v[j] + t[j] + carry;
            t[j - 1] = (cc_u32)uv;
            carry = uv >> 32;
        }
        uv = (cc_u64)t[5] + carry;
        t[4] = (cc_u32)uv;
        t[5] = t[6] + (cc_u32)(uv >> 32);
    }
    CcInteger r = {{t[0], t[1], t[2], t[3], t[4]}};
    if (t[5] != 0 || cc_cmp(r, n) >= 0) r = cc_sub(r, n);
    return r;
}
CC_HD CcInteger cc_mulmod(CcInteger a, CcInteger b, CcInteger n)
{
    // Fast path for the published ECCp-131 prime.  Two REDCs compute the
    // ordinary product without converting either operand into Montgomery form:
    // REDC(REDC(a,b), R^2 mod n) = a*b mod n.
    CcInteger mod = {{0x6B3ABC0Bu, 0x194C4318u, 0x93469E33u, 0x8E1D43F2u,
                      0x00000004u}};
    if (cc_eq(n, mod)) {
        CcInteger r2 = {{0x92600513u, 0xF95D709Fu, 0xB65EF639u, 0xF3D6FA1Fu,
                         0x00000003u}};
        CcInteger r = cc_mont_mul(a, b, n, 0x985B105Du);
        return cc_mont_mul(r, r2, n, 0x985B105Du);
    }
    CcInteger r = cc_zero();
    for (int i = 0; i < 131; ++i) {
        if ((b.v[i / 32] >> (i % 32)) & 1u) r = cc_addmod(r, a, n);
        a = cc_addmod(a, a, n);
    }
    return r;
}
CC_HD CcInteger cc_invmod(CcInteger a, CcInteger n)
{
    if (cc_is_zero(a)) return cc_zero();
    // Binary extended Euclid on three 64-bit limbs (192 bits), enough for the
    // five 32-bit limbs of the 131-bit field and scalar orders.
    CcWide3 u = cc_w3_from(a), v = cc_w3_from(n), mod = cc_w3_from(n);
    CcWide3 x = {{1, 0, 0}}, y = {{0, 0, 0}};
    while (!cc_w3_one(u) && !cc_w3_one(v)) {
        while (!(u.v[0] & 1)) {
            u = cc_w3_shr(u);
            x = cc_w3_halfmod(x, mod);
        }
        while (!(v.v[0] & 1)) {
            v = cc_w3_shr(v);
            y = cc_w3_halfmod(y, mod);
        }
        if (cc_w3_ge(u, v)) {
            u = cc_w3_sub(u, v);
            x = cc_w3_ge(x, y) ? cc_w3_sub(x, y)
                               : cc_w3_sub(mod, cc_w3_sub(y, x));
        } else {
            v = cc_w3_sub(v, u);
            y = cc_w3_ge(y, x) ? cc_w3_sub(y, x)
                               : cc_w3_sub(mod, cc_w3_sub(x, y));
        }
    }
    return cc_w3_to(cc_w3_one(u) ? x : y);
}
CC_HD CcInteger cc_gf_shift(CcInteger a, CcInteger polynomial)
{
    a = cc_shl(a);
    if (a.v[4] & 8u) a = cc_xor(a, polynomial);
    return a;
}
CC_HD CcInteger cc_gf_mul(CcInteger a, CcInteger b, CcInteger polynomial)
{
    // 4-bit Horner window.  For the published degree-131 polynomial,
    // x^131 = x^13 + x^2 + x + 1, so the four overflow bits after <<4 reduce
    // with one small carry-less multiply of the low polynomial word.
    CcInteger q = polynomial;
    q.v[4] &= 7u; // remove the monic x^131 term
    cc_u32 q0 = q.v[0];
    bool small_q = q.v[4] == 0 && q.v[3] == 0 && q.v[2] == 0 &&
                   q.v[1] == 0 && q0 < (1u << 29);
    if (!small_q) {
        CcInteger r = cc_zero();
        for (int i = 0; i < 131; ++i) {
            if ((b.v[i / 32] >> (i % 32)) & 1u) r = cc_xor(r, a);
            a = cc_gf_shift(a, polynomial);
        }
        return r;
    }
    CcInteger t[16];
    CcInteger a2 = cc_gf_shift(a, polynomial);
    CcInteger a4 = cc_gf_shift(a2, polynomial);
    CcInteger a8 = cc_gf_shift(a4, polynomial);
    t[0] = cc_zero();
    t[1] = a;
    t[2] = a2;
    t[3] = cc_xor(a, a2);
    t[4] = a4;
    t[5] = cc_xor(a, a4);
    t[6] = cc_xor(a2, a4);
    t[7] = cc_xor(t[3], a4);
    t[8] = a8;
    t[9] = cc_xor(a, a8);
    t[10] = cc_xor(a2, a8);
    t[11] = cc_xor(t[3], a8);
    t[12] = cc_xor(a4, a8);
    t[13] = cc_xor(t[5], a8);
    t[14] = cc_xor(t[6], a8);
    t[15] = cc_xor(t[7], a8);
    CcInteger r = cc_zero();
    for (int nib = 32; nib >= 0; --nib) {
        for (int i = 4; i > 0; --i)
            r.v[i] = (r.v[i] << 4) | (r.v[i - 1] >> 28);
        r.v[0] <<= 4;
        cc_u32 h = r.v[4] >> 3;
        r.v[4] &= 7u;
        cc_u32 red = ((cc_u32)-(h & 1u)) & q0;
        red ^= ((cc_u32)-(h & 2u)) & (q0 << 1);
        red ^= ((cc_u32)-(h & 4u)) & (q0 << 2);
        red ^= ((cc_u32)-(h & 8u)) & (q0 << 3);
        r.v[0] ^= red;
        cc_u32 nibble;
        if (nib == 32) {
            nibble = b.v[4] & 15u;
        } else {
            nibble = (b.v[nib >> 3] >> ((nib & 7) * 4)) & 15u;
        }
        r = cc_xor(r, t[nibble]);
    }
    return r;
}
CC_HD int cc_degree(CcInteger a)
{
    for (int i = 4; i >= 0; --i) {
        cc_u32 w = a.v[i];
        if (w != 0) {
            int bit = 0;
            if (w >> 16) { w >>= 16; bit += 16; }
            if (w >> 8) { w >>= 8; bit += 8; }
            if (w >> 4) { w >>= 4; bit += 4; }
            if (w >> 2) { w >>= 2; bit += 2; }
            if (w >> 1) { w >>= 1; bit += 1; }
            return i * 32 + bit;
        }
    }
    return -1;
}
CC_HD CcWide3 cc_gf3_xor(CcWide3 a, CcWide3 b)
{
    a.v[0] ^= b.v[0];
    a.v[1] ^= b.v[1];
    a.v[2] ^= b.v[2];
    return a;
}
CC_HD CcWide3 cc_gf3_shl(CcWide3 a, int j)
{
    if (j == 0) return a;
    if (j < 64) {
        CcWide3 r;
        cc_u64 c0 = a.v[0] >> (64 - j);
        cc_u64 c1 = a.v[1] >> (64 - j);
        r.v[0] = a.v[0] << j;
        r.v[1] = (a.v[1] << j) | c0;
        r.v[2] = (a.v[2] << j) | c1;
        return r;
    }
    int wi = j >> 6, bi = j & 63;
    CcWide3 r = {{0, 0, 0}};
    for (int i = 0; i < 3; ++i) {
        int src = i - wi;
        if (src < 0) continue;
        if (bi == 0) {
            r.v[i] = a.v[src];
        } else {
            cc_u64 lo = a.v[src] << bi;
            cc_u64 hi = src > 0 ? a.v[src - 1] >> (64 - bi) : 0;
            r.v[i] = lo | hi;
        }
    }
    return r;
}
CC_HD CcWide3 cc_gf3_mulx(CcWide3 a, CcWide3 polynomial)
{
    cc_u64 c0 = a.v[0] >> 63, c1 = a.v[1] >> 63;
    a.v[0] <<= 1;
    a.v[1] = (a.v[1] << 1) | c0;
    a.v[2] = (a.v[2] << 1) | c1;
    if ((a.v[2] >> 3) & 1) a = cc_gf3_xor(a, polynomial);
    return a;
}
CC_HD CcWide3 cc_gf3_mulx_k(CcWide3 a, int k, CcWide3 polynomial)
{
    if (k <= 0) return a;
    // Published binary polynomial: x^131 = x^13 + x^2 + x + 1.  Up to 61
    // pending shifts fit the 192-bit workspace; fold all high bits at once.
    if (polynomial.v[0] == 0x2007u && polynomial.v[1] == 0 &&
        polynomial.v[2] == 8u) {
        while (k > 61) {
            a = cc_gf3_mulx(a, polynomial);
            --k;
        }
        if (k == 0) return a;
        cc_u64 c0 = a.v[0] >> (64 - k);
        cc_u64 c1 = a.v[1] >> (64 - k);
        a.v[0] <<= k;
        a.v[1] = (a.v[1] << k) | c0;
        a.v[2] = (a.v[2] << k) | c1;
        cc_u64 hi = a.v[2] >> 3;
        a.v[2] &= 7u;
        cc_u64 low = hi ^ (hi << 1) ^ (hi << 2) ^ (hi << 13);
        cc_u64 high = hi >> 51;
        a.v[0] ^= low;
        a.v[1] ^= high;
        return a;
    }
    for (int i = 0; i < k; ++i) a = cc_gf3_mulx(a, polynomial);
    return a;
}
CC_HD int cc_gf3_deg(CcWide3 a)
{
    for (int i = 2; i >= 0; --i) {
        cc_u64 w = a.v[i];
        if (w != 0) {
            int bit = 0;
            if (w >> 32) { w >>= 32; bit += 32; }
            if (w >> 16) { w >>= 16; bit += 16; }
            if (w >> 8) { w >>= 8; bit += 8; }
            if (w >> 4) { w >>= 4; bit += 4; }
            if (w >> 2) { w >>= 2; bit += 2; }
            if (w >> 1) { w >>= 1; bit += 1; }
            return i * 64 + bit;
        }
    }
    return -1;
}
CC_HD CcInteger cc_gf_inv(CcInteger a, CcInteger polynomial)
{
    if (cc_is_zero(a)) return cc_zero();
    CcWide3 u = cc_w3_from(a), v = cc_w3_from(polynomial);
    CcWide3 x = {{1, 0, 0}}, y = {{0, 0, 0}};
    CcWide3 poly = cc_w3_from(polynomial);
    int du = cc_gf3_deg(u), dv = cc_gf3_deg(v);
    while (!cc_w3_one(u)) {
        int j = du - dv;
        if (j < 0) {
            CcWide3 t = u; u = v; v = t;
            t = x; x = y; y = t;
            int d = du; du = dv; dv = d;
            j = -j;
        }
        u = cc_gf3_xor(u, cc_gf3_shl(v, j));
        x = cc_gf3_xor(x, cc_gf3_mulx_k(y, j, poly));
        du = cc_gf3_deg(u);
    }
    return cc_w3_to(x);
}
CC_HD CcInteger cc_fadd(CcCurve c, CcInteger a, CcInteger b)
{
    return c.binary ? cc_xor(a, b) : cc_addmod(a, b, c.modulus);
}
CC_HD CcInteger cc_fsub(CcCurve c, CcInteger a, CcInteger b)
{
    return c.binary ? cc_xor(a, b) : cc_submod(a, b, c.modulus);
}
CC_HD CcInteger cc_fmul(CcCurve c, CcInteger a, CcInteger b)
{
    return c.binary ? cc_gf_mul(a, b, c.modulus) : cc_mulmod(a, b, c.modulus);
}
CC_HD CcInteger cc_finv(CcCurve c, CcInteger a)
{
    return c.binary ? cc_gf_inv(a, c.modulus) : cc_invmod(a, c.modulus);
}
CC_HD CcPoint cc_infinity()
{
    CcPoint p;
    p.x = cc_zero();
    p.y = cc_zero();
    p.infinity = 1;
    return p;
}
CC_HD bool cc_point_eq(CcPoint p, CcPoint q)
{
    if (p.infinity || q.infinity) return p.infinity == q.infinity;
    return cc_eq(p.x, q.x) && cc_eq(p.y, q.y);
}
CC_HD CcPoint cc_point_add(CcCurve c, CcPoint p, CcPoint q)
{
    if (p.infinity) return q;
    if (q.infinity) return p;
    bool same_x = cc_eq(p.x, q.x);
    CcInteger slope;
    if (c.binary) {
        if (same_x) {
            if (!cc_eq(p.y, q.y) || cc_is_zero(p.x)) return cc_infinity();
            slope = cc_fadd(c, p.x, cc_fmul(c, p.y, cc_finv(c, p.x)));
        } else {
            slope = cc_fmul(c, cc_fadd(c, p.y, q.y), cc_finv(c, cc_fadd(c, p.x, q.x)));
        }
        CcPoint r;
        r.infinity = 0;
        r.x = cc_fadd(c, cc_fadd(c, cc_fmul(c, slope, slope), slope), c.a);
        if (same_x) {
            r.y = cc_fadd(c, cc_fmul(c, p.x, p.x), cc_fmul(c, cc_fadd(c, slope, cc_one()), r.x));
        } else {
            r.x = cc_fadd(c, r.x, cc_fadd(c, p.x, q.x));
            r.y = cc_fadd(c, cc_fadd(c, cc_fmul(c, slope, cc_fadd(c, p.x, r.x)), r.x), p.y);
        }
        return r;
    }
    if (same_x) {
        if (!cc_eq(p.y, q.y) || cc_is_zero(p.y)) return cc_infinity();
        CcInteger x2 = cc_fmul(c, p.x, p.x);
        slope = cc_fmul(c, cc_fadd(c, cc_fadd(c, cc_fadd(c, x2, x2), x2), c.a),
                        cc_finv(c, cc_fadd(c, p.y, p.y)));
    } else {
        slope = cc_fmul(c, cc_fsub(c, q.y, p.y), cc_finv(c, cc_fsub(c, q.x, p.x)));
    }
    CcPoint r;
    r.infinity = 0;
    r.x = cc_fsub(c, cc_fsub(c, cc_fmul(c, slope, slope), p.x), q.x);
    r.y = cc_fsub(c, cc_fmul(c, slope, cc_fsub(c, p.x, r.x)), p.y);
    return r;
}
CC_HD CcPoint cc_point_mul(CcCurve c, CcPoint p, CcInteger k)
{
    CcPoint r = cc_infinity();
    for (int i = 130; i >= 0; --i) {
        r = cc_point_add(c, r, r);
        if ((k.v[i / 32] >> (i % 32)) & 1u) r = cc_point_add(c, r, p);
    }
    return r;
}
// Negation map: choose one representative of {P, -P}.  On a binary curve
// -(x, y) = (x, y + x); on a prime curve -(x, y) = (x, p - y).  Ties (2-torsion,
// x = 0, y = 0 and infinity) are fixed points and never flip.  The comparison is
// a total order on the two candidates, so the choice is deterministic.
CC_HD int cc_point_canon(CcCurve c, CcPoint p, CcPoint *out)
{
    *out = p;
    if (p.infinity) return 0;
    CcInteger ny = c.binary ? cc_xor(p.y, p.x) : cc_sub(c.modulus, p.y);
    if (cc_cmp(ny, p.y) < 0) {
        out->y = ny;
        return 1;
    }
    return 0;
}
CC_HD CcInteger cc_negmod(CcInteger a, CcInteger n)
{
    return cc_is_zero(a) ? a : cc_sub(n, a);
}
CC_HD CcWalk cc_walk_canon(CcCurve c, CcWalk w)
{
    CcPoint rep;
    if (cc_point_canon(c, w.point, &rep)) {
        w.point = rep;
        w.a = cc_negmod(w.a, c.order);
        w.b = cc_negmod(w.b, c.order);
    }
    return w;
}
CC_HD bool cc_point_same_class(CcPoint p, CcPoint q)
{
    if (p.infinity || q.infinity) return p.infinity == q.infinity;
    // On both curve forms a given x has the two y values y and -y.
    return cc_eq(p.x, q.x);
}
CC_HD CcWalk cc_walk_step(CcCurve c, CcWalk w)
{
    // Keep the orientation of the group element and its tags.  The step is
    // equivariant, f(-P) = -f(P), and the partition only reads x, which is
    // sign-invariant.  Canonicalising the state after every step would create
    // short 2-cycles: P -> -(P+J), then -(P+J) -> P.
    cc_u32 hash = 2166136261u;
    for (int i = 0; i < 5; ++i) hash = (hash ^ w.point.x.v[i]) * 16777619u;
    hash = (hash ^ w.point.infinity) * 16777619u;
    // Infinity must leave infinity: never select doubling there.  Prefer a
    // finite jump (target, then generator) so the walk cannot absorb.
    cc_u32 bucket = hash % 3u;
    if (w.point.infinity) {
        if (!c.target.infinity) bucket = 1u;
        else if (!c.generator.infinity) bucket = 0u;
        else bucket = 2u;
    }
    if (bucket == 0) {
        w.point = cc_point_add(c, w.point, c.generator);
        w.a = cc_addmod(w.a, cc_one(), c.order);
    } else if (bucket == 1) {
        w.point = cc_point_add(c, w.point, c.target);
        w.b = cc_addmod(w.b, cc_one(), c.order);
    } else {
        w.point = cc_point_add(c, w.point, w.point);
        w.a = cc_addmod(w.a, w.a, c.order);
        w.b = cc_addmod(w.b, w.b, c.order);
    }
    return w;
}
CC_HD CcRho cc_rho_advance(CcCurve c, CcRho r, cc_u32 steps)
{
    for (cc_u32 i = 0; i < steps && !r.collision; ++i) {
        r.tortoise = cc_walk_step(c, r.tortoise);
        r.hare = cc_walk_step(c, cc_walk_step(c, r.hare));
        if (++r.iterations_lo == 0) ++r.iterations_hi;
        if (cc_point_same_class(r.tortoise.point, r.hare.point)) {
            // Normalize the colliding pair to the same representative and flip
            // tags with the negated point.  Host solving then sees equal
            // points with consistent (a, b) tags and needs no protocol change.
            r.tortoise = cc_walk_canon(c, r.tortoise);
            r.hare = cc_walk_canon(c, r.hare);
            r.collision = 1;
        }
    }
    return r;
}
#endif
