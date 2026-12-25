#include "cryptanalysis/cn04_tree8_ifma.h"

#include <string.h>

int ca_cn04_ifma_available(void) {
#if defined(__AVX512IFMA__) && defined(__AVX512VL__)
    return 1;
#else
    return 0;
#endif
}

#if defined(__AVX512IFMA__) && defined(__AVX512VL__)

static const uint64_t MASK52 = (1ULL << 52) - 1;
static const uint64_t R260   = 0x1000003D10ULL; /* 2^260 mod (2^256 - 2^32 - 977) */
static const uint64_t PC     = 0x1000003D1ULL;  /* 2^256 - p */

static __m512i g_bias[5];
static int g_inited = 0;

static inline __m512i mlo(__m512i acc, __m512i a, __m512i b) {
    return _mm512_madd52lo_epu64(acc, a, b);
}
static inline __m512i mhi(__m512i acc, __m512i a, __m512i b) {
    return _mm512_madd52hi_epu64(acc, a, b);
}

void ca_cn04_fe8_init(void) {
    if (g_inited) return;
    const uint64_t p0 = 0xFFFFEFFFFFC2FULL;
    const uint64_t p1 = 0xFFFFFFFFFFFFFULL;
    const uint64_t p2 = 0xFFFFFFFFFFFFFULL;
    const uint64_t p3 = 0xFFFFFFFFFFFFFULL;
    const uint64_t p4 = 0x0FFFFFFFFFFFFULL;
    /* Use 32*p so g_bias[4] (~2*2^52) is strictly greater than any normalized
     * 52-bit limb b.v[4] < 2^52, preventing uint64_t underflow in fe8_sub. */
    unsigned __int128 c = (unsigned __int128)p0 * 32;
    uint64_t b0 = (uint64_t)(c & MASK52); c >>= 52;
    c += (unsigned __int128)p1 * 32; uint64_t b1 = (uint64_t)(c & MASK52); c >>= 52;
    c += (unsigned __int128)p2 * 32; uint64_t b2 = (uint64_t)(c & MASK52); c >>= 52;
    c += (unsigned __int128)p3 * 32; uint64_t b3 = (uint64_t)(c & MASK52); c >>= 52;
    c += (unsigned __int128)p4 * 32; uint64_t b4 = (uint64_t)c;
    g_bias[0] = _mm512_set1_epi64((long long)(b0 + (4ULL << 52)));
    g_bias[1] = _mm512_set1_epi64((long long)(b1 + (4ULL << 52) - 4));
    g_bias[2] = _mm512_set1_epi64((long long)(b2 + (4ULL << 52) - 4));
    g_bias[3] = _mm512_set1_epi64((long long)(b3 + (4ULL << 52) - 4));
    g_bias[4] = _mm512_set1_epi64((long long)(b4 - 4));
    g_inited = 1;
}

static inline void fe8_norm_inl(ca_cn04_fe8 *a) {
    const __m512i mask = _mm512_set1_epi64((long long)MASK52);
    const __m512i r260 = _mm512_set1_epi64((long long)R260);
    __m512i c;
    c = _mm512_srli_epi64(a->v[0], 52); a->v[0] = _mm512_and_si512(a->v[0], mask); a->v[1] = _mm512_add_epi64(a->v[1], c);
    c = _mm512_srli_epi64(a->v[1], 52); a->v[1] = _mm512_and_si512(a->v[1], mask); a->v[2] = _mm512_add_epi64(a->v[2], c);
    c = _mm512_srli_epi64(a->v[2], 52); a->v[2] = _mm512_and_si512(a->v[2], mask); a->v[3] = _mm512_add_epi64(a->v[3], c);
    c = _mm512_srli_epi64(a->v[3], 52); a->v[3] = _mm512_and_si512(a->v[3], mask); a->v[4] = _mm512_add_epi64(a->v[4], c);
    c = _mm512_srli_epi64(a->v[4], 52); a->v[4] = _mm512_and_si512(a->v[4], mask);
    a->v[0] = mlo(a->v[0], c, r260);
    a->v[1] = mhi(a->v[1], c, r260);
    c = _mm512_srli_epi64(a->v[0], 52); a->v[0] = _mm512_and_si512(a->v[0], mask); a->v[1] = _mm512_add_epi64(a->v[1], c);
    c = _mm512_srli_epi64(a->v[1], 52); a->v[1] = _mm512_and_si512(a->v[1], mask); a->v[2] = _mm512_add_epi64(a->v[2], c);
}

static inline void fe8_add_inl(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b) {
    r->v[0] = _mm512_add_epi64(a->v[0], b->v[0]);
    r->v[1] = _mm512_add_epi64(a->v[1], b->v[1]);
    r->v[2] = _mm512_add_epi64(a->v[2], b->v[2]);
    r->v[3] = _mm512_add_epi64(a->v[3], b->v[3]);
    r->v[4] = _mm512_add_epi64(a->v[4], b->v[4]);
}

static inline void fe8_sub_inl(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b_in) {
    ca_cn04_fe8 b = *b_in;
    fe8_norm_inl(&b);
    r->v[0] = _mm512_sub_epi64(_mm512_add_epi64(a->v[0], g_bias[0]), b.v[0]);
    r->v[1] = _mm512_sub_epi64(_mm512_add_epi64(a->v[1], g_bias[1]), b.v[1]);
    r->v[2] = _mm512_sub_epi64(_mm512_add_epi64(a->v[2], g_bias[2]), b.v[2]);
    r->v[3] = _mm512_sub_epi64(_mm512_add_epi64(a->v[3], g_bias[3]), b.v[3]);
    r->v[4] = _mm512_sub_epi64(_mm512_add_epi64(a->v[4], g_bias[4]), b.v[4]);
    fe8_norm_inl(r);
}

/* Fold 10-limb product t0..t9 into normalized 5x52-bit r. */
static inline void fe8_fold_10(ca_cn04_fe8 *r,
                               __m512i t0, __m512i t1, __m512i t2, __m512i t3, __m512i t4,
                               __m512i t5, __m512i t6, __m512i t7, __m512i t8, __m512i t9) {
    const __m512i z = _mm512_setzero_si512();
    const __m512i r260 = _mm512_set1_epi64((long long)R260);
    const __m512i mask = _mm512_set1_epi64((long long)MASK52);

    __m512i c;
    c = _mm512_srli_epi64(t5, 52); t5 = _mm512_and_si512(t5, mask); t6 = _mm512_add_epi64(t6, c);
    c = _mm512_srli_epi64(t6, 52); t6 = _mm512_and_si512(t6, mask); t7 = _mm512_add_epi64(t7, c);
    c = _mm512_srli_epi64(t7, 52); t7 = _mm512_and_si512(t7, mask); t8 = _mm512_add_epi64(t8, c);
    c = _mm512_srli_epi64(t8, 52); t8 = _mm512_and_si512(t8, mask); t9 = _mm512_add_epi64(t9, c);
    __m512i c9 = _mm512_srli_epi64(t9, 52); t9 = _mm512_and_si512(t9, mask);

    t0 = mlo(t0, t5, r260); t1 = mhi(t1, t5, r260);
    t1 = mlo(t1, t6, r260); t2 = mhi(t2, t6, r260);
    t2 = mlo(t2, t7, r260); t3 = mhi(t3, t7, r260);
    t3 = mlo(t3, t8, r260); t4 = mhi(t4, t8, r260);
    t4 = mlo(t4, t9, r260); __m512i ov = mhi(z, t9, r260);
    ov = mlo(ov, c9, r260);

    r->v[0] = t0; r->v[1] = t1; r->v[2] = t2; r->v[3] = t3; r->v[4] = t4;
    fe8_norm_inl(r);
    __m512i ov_lo = _mm512_and_si512(ov, mask);
    __m512i ov_hi = _mm512_srli_epi64(ov, 52);
    r->v[0] = mlo(r->v[0], ov_lo, r260);
    r->v[1] = mhi(r->v[1], ov_lo, r260);
    r->v[1] = mlo(r->v[1], ov_hi, r260);
    r->v[2] = mhi(r->v[2], ov_hi, r260);
    fe8_norm_inl(r);
}

/* Fast inline 5x52 mul (25 IFMA pairs). Assumes inputs fit in 52 bits after norm. */
static inline void fe8_mul_inl(ca_cn04_fe8 *r, const ca_cn04_fe8 *a_in, const ca_cn04_fe8 *b_in, int need_norm) {
    ca_cn04_fe8 a = *a_in, b = *b_in;
    if (need_norm) {
        fe8_norm_inl(&a);
        fe8_norm_inl(&b);
    }
    const __m512i z = _mm512_setzero_si512();
    __m512i t0 = z, t1 = z, t2 = z, t3 = z, t4 = z;
    __m512i t5 = z, t6 = z, t7 = z, t8 = z, t9 = z;

    #define MAC(lo_acc, hi_acc, ai, bj) do { \
        lo_acc = mlo(lo_acc, a.v[ai], b.v[bj]); \
        hi_acc = mhi(hi_acc, a.v[ai], b.v[bj]); \
    } while (0)

    MAC(t0, t1, 0, 0);
    MAC(t1, t2, 0, 1); MAC(t1, t2, 1, 0);
    MAC(t2, t3, 0, 2); MAC(t2, t3, 1, 1); MAC(t2, t3, 2, 0);
    MAC(t3, t4, 0, 3); MAC(t3, t4, 1, 2); MAC(t3, t4, 2, 1); MAC(t3, t4, 3, 0);
    MAC(t4, t5, 0, 4); MAC(t4, t5, 1, 3); MAC(t4, t5, 2, 2); MAC(t4, t5, 3, 1); MAC(t4, t5, 4, 0);
    MAC(t5, t6, 1, 4); MAC(t5, t6, 2, 3); MAC(t5, t6, 3, 2); MAC(t5, t6, 4, 1);
    MAC(t6, t7, 2, 4); MAC(t6, t7, 3, 3); MAC(t6, t7, 4, 2);
    MAC(t7, t8, 3, 4); MAC(t7, t8, 4, 3);
    MAC(t8, t9, 4, 4);
    #undef MAC

    fe8_fold_10(r, t0, t1, t2, t3, t4, t5, t6, t7, t8, t9);
}

/* Fast symmetric 5x52 squaring: 15 IFMA pairs instead of 25 (-40% mult instructions!). */
static inline void fe8_sqr_inl(ca_cn04_fe8 *r, const ca_cn04_fe8 *a_in, int need_norm) {
    ca_cn04_fe8 a = *a_in;
    if (need_norm) fe8_norm_inl(&a);
    const __m512i z = _mm512_setzero_si512();
    const __m512i a0 = a.v[0], a1 = a.v[1], a2 = a.v[2], a3 = a.v[3], a4 = a.v[4];
    const __m512i a0_2 = _mm512_add_epi64(a0, a0);
    const __m512i a1_2 = _mm512_add_epi64(a1, a1);
    const __m512i a2_2 = _mm512_add_epi64(a2, a2);
    const __m512i a3_2 = _mm512_add_epi64(a3, a3);
    /* Wait: 2*ai can be 53 bits, so use lo/hi of (ai * aj) doubled in accumulator instead
     * to stay strictly within 52-bit IFMA inputs (zero dropped top bits!). */
    (void)a0_2; (void)a1_2; (void)a2_2; (void)a3_2;

    /* Accumulate off-diagonal pairs separately, shift left by 1, then add diagonal squares. */
    __m512i d0 = z, d1 = z, d2 = z, d3 = z, d4 = z, d5 = z, d6 = z, d7 = z, d8 = z, d9 = z;
    __m512i o1 = z, o2 = z, o3 = z, o4 = z, o5 = z, o6 = z, o7 = z, o8 = z;

    #define MAC(lo_acc, hi_acc, x, y) do { \
        lo_acc = mlo(lo_acc, x, y); \
        hi_acc = mhi(hi_acc, x, y); \
    } while (0)

    /* Off-diagonal i < j (10 IFMA pairs) */
    MAC(o1, o2, a0, a1);
    MAC(o2, o3, a0, a2);
    MAC(o3, o4, a0, a3); MAC(o3, o4, a1, a2);
    MAC(o4, o5, a0, a4); MAC(o4, o5, a1, a3);
    MAC(o5, o6, a1, a4); MAC(o5, o6, a2, a3);
    MAC(o6, o7, a2, a4);
    MAC(o7, o8, a3, a4);

    /* Diagonal i == j (5 IFMA pairs) */
    MAC(d0, d1, a0, a0);
    MAC(d2, d3, a1, a1);
    MAC(d4, d5, a2, a2);
    MAC(d6, d7, a3, a3);
    MAC(d8, d9, a4, a4);
    #undef MAC

    /* Combine: diag + 2 * off_diag (max limb ~5*2^52 < 2^55, safe in 64-bit) */
    __m512i t0 = d0;
    __m512i t1 = _mm512_add_epi64(d1, _mm512_add_epi64(o1, o1));
    __m512i t2 = _mm512_add_epi64(d2, _mm512_add_epi64(o2, o2));
    __m512i t3 = _mm512_add_epi64(d3, _mm512_add_epi64(o3, o3));
    __m512i t4 = _mm512_add_epi64(d4, _mm512_add_epi64(o4, o4));
    __m512i t5 = _mm512_add_epi64(d5, _mm512_add_epi64(o5, o5));
    __m512i t6 = _mm512_add_epi64(d6, _mm512_add_epi64(o6, o6));
    __m512i t7 = _mm512_add_epi64(d7, _mm512_add_epi64(o7, o7));
    __m512i t8 = _mm512_add_epi64(d8, _mm512_add_epi64(o8, o8));
    __m512i t9 = d9;

    fe8_fold_10(r, t0, t1, t2, t3, t4, t5, t6, t7, t8, t9);
}

/* Public wrappers (always safe on arbitrary unnormalized inputs) */
void ca_cn04_fe8_norm(ca_cn04_fe8 *a) { fe8_norm_inl(a); }
void ca_cn04_fe8_add(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b) { fe8_add_inl(r, a, b); }
void ca_cn04_fe8_sub(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b) { fe8_sub_inl(r, a, b); }
void ca_cn04_fe8_mul(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b) { fe8_mul_inl(r, a, b, 1); }
void ca_cn04_fe8_sqr(ca_cn04_fe8 *r, const ca_cn04_fe8 *a) { fe8_sqr_inl(r, a, 1); }

void ca_cn04_fe8_extract_mod_p(uint64_t out[4], const ca_cn04_fe8 *a, int lane) {
    uint64_t limbs[5], tmp[8];
    for (int i = 0; i < 5; i++) {
        _mm512_storeu_si512(tmp, a->v[i]);
        limbs[i] = tmp[lane];
    }
    uint64_t norm[5];
    unsigned __int128 carry = 0;
    for (int i = 0; i < 5; i++) {
        carry += limbs[i];
        norm[i] = (uint64_t)(carry & MASK52);
        carry >>= 52;
    }
    carry *= R260;
    for (int i = 0; i < 5; i++) {
        carry += norm[i];
        norm[i] = (uint64_t)(carry & MASK52);
        carry >>= 52;
    }
    uint64_t q0 = norm[0] | (norm[1] << 52);
    uint64_t q1 = (norm[1] >> 12) | (norm[2] << 40);
    uint64_t q2 = (norm[2] >> 24) | (norm[3] << 28);
    uint64_t q3 = (norm[3] >> 36) | (norm[4] << 16);
    uint64_t hi = (norm[4] >> 48) + (uint64_t)(carry << 4);
    unsigned __int128 r = (unsigned __int128)hi * PC + q0;
    out[0] = (uint64_t)r; r >>= 64;
    r += q1; out[1] = (uint64_t)r; r >>= 64;
    r += q2; out[2] = (uint64_t)r; r >>= 64;
    r += q3; out[3] = (uint64_t)r; r >>= 64;
    const uint64_t P[4] = {0xFFFFFFFEFFFFFC2FULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFFULL};
    for (int k = 0; k < 2; k++) {
        int ge = (r > 0);
        if (!ge) {
            if (out[3] != P[3]) ge = out[3] > P[3];
            else if (out[2] != P[2]) ge = out[2] > P[2];
            else if (out[1] != P[1]) ge = out[1] > P[1];
            else ge = out[0] >= P[0];
        }
        if (ge) {
            unsigned __int128 t = (unsigned __int128)out[0] + PC;
            out[0] = (uint64_t)t; t = (t >> 64) + out[1];
            out[1] = (uint64_t)t; t = (t >> 64) + out[2];
            out[2] = (uint64_t)t; t = (t >> 64) + out[3];
            out[3] = (uint64_t)t; r = 0;
        }
    }
}

static inline void pair_step(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No,
                             const ca_cn04_fe8 *xa, const ca_cn04_fe8 *na,
                             const ca_cn04_fe8 *xb, const ca_cn04_fe8 *nb,
                             const ca_cn04_fe8 *li, const ca_cn04_fe8 *W, const ca_cn04_fe8 *T) {
    ca_cn04_fe8 t1, t2, m, w;
    fe8_sub_inl(&t1, nb, na);
    fe8_mul_inl(&m, li, &t1, 0);
    fe8_add_inl(&t1, xa, xb);
    fe8_norm_inl(&t1);
    fe8_mul_inl(&w, W, &t1, 0);
    fe8_sqr_inl(Xo, &m, 0);
    fe8_sub_inl(Xo, Xo, &w);
    fe8_add_inl(&t1, Xo, Xo);
    fe8_sub_inl(&t1, &w, &t1);
    fe8_mul_inl(&t1, &m, &t1, 0);
    fe8_add_inl(&t2, na, nb);
    fe8_norm_inl(&t2);
    fe8_mul_inl(&t2, T, &t2, 0);
    fe8_sub_inl(No, &t1, &t2);
}

void ca_cn04_secp256k1_tree8_8x(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No, ca_cn04_fe8 *Zo,
                                const ca_cn04_fe8 x[8], const ca_cn04_fe8 n[8]) {
    ca_cn04_fe8 one;
    one.v[0] = _mm512_set1_epi64(1);
    one.v[1] = one.v[2] = one.v[3] = one.v[4] = _mm512_setzero_si512();

    ca_cn04_fe8 h1[4], p1_1, p1_2, E1, s1_2, l[4], W1, T1, Z1;
    for (int i = 0; i < 4; i++) fe8_sub_inl(&h1[i], &x[2 * i + 1], &x[2 * i]);
    fe8_mul_inl(&p1_1, &h1[0], &h1[1], 0);
    fe8_mul_inl(&p1_2, &p1_1, &h1[2], 0);
    fe8_mul_inl(&E1, &p1_2, &h1[3], 0);
    fe8_mul_inl(&s1_2, &h1[2], &h1[3], 0);
    fe8_mul_inl(&l[0], &h1[1], &s1_2, 0);
    fe8_mul_inl(&l[1], &h1[0], &s1_2, 0);
    fe8_mul_inl(&l[2], &p1_1, &h1[3], 0);
    l[3] = p1_2;
    fe8_sqr_inl(&W1, &E1, 0); fe8_add_inl(&W1, &W1, &W1); fe8_add_inl(&W1, &W1, &W1); fe8_norm_inl(&W1);
    fe8_mul_inl(&T1, &W1, &E1, 0);
    fe8_add_inl(&Z1, &E1, &E1); fe8_norm_inl(&Z1);
    ca_cn04_fe8 X1[4], N1[4];
    for (int i = 0; i < 4; i++)
        pair_step(&X1[i], &N1[i], &x[2 * i], &n[2 * i], &x[2 * i + 1], &n[2 * i + 1], &l[i], &W1, &T1);

    ca_cn04_fe8 h2_0, h2_1, E2, W2, T2, Z2, X2[2], N2[2];
    fe8_sub_inl(&h2_0, &X1[1], &X1[0]);
    fe8_sub_inl(&h2_1, &X1[3], &X1[2]);
    fe8_mul_inl(&E2, &h2_0, &h2_1, 0);
    fe8_sqr_inl(&W2, &E2, 0); fe8_add_inl(&W2, &W2, &W2); fe8_add_inl(&W2, &W2, &W2); fe8_norm_inl(&W2);
    fe8_mul_inl(&T2, &W2, &E2, 0);
    fe8_mul_inl(&Z2, &Z1, &E2, 0); fe8_add_inl(&Z2, &Z2, &Z2); fe8_norm_inl(&Z2);
    pair_step(&X2[0], &N2[0], &X1[0], &N1[0], &X1[1], &N1[1], &h2_1, &W2, &T2);
    pair_step(&X2[1], &N2[1], &X1[2], &N1[2], &X1[3], &N1[3], &h2_0, &W2, &T2);

    ca_cn04_fe8 h3, W3, T3;
    fe8_sub_inl(&h3, &X2[1], &X2[0]);
    fe8_sqr_inl(&W3, &h3, 0); fe8_add_inl(&W3, &W3, &W3); fe8_add_inl(&W3, &W3, &W3); fe8_norm_inl(&W3);
    fe8_mul_inl(&T3, &W3, &h3, 0);
    fe8_mul_inl(Zo, &Z2, &h3, 0); fe8_add_inl(Zo, Zo, Zo); fe8_norm_inl(Zo);
    pair_step(Xo, No, &X2[0], &N2[0], &X2[1], &N2[1], &one, &W3, &T3);
}

uint8_t ca_cn04_secp256k1_tree8_8x_checked(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No, ca_cn04_fe8 *Zo,
                                           const ca_cn04_fe8 x[8], const ca_cn04_fe8 n[8]) {
    ca_cn04_secp256k1_tree8_8x(Xo, No, Zo, x, n);
    uint8_t bad_mask = 0;
    for (int lane = 0; lane < 8; lane++) {
        uint64_t z[4];
        ca_cn04_fe8_extract_mod_p(z, Zo, lane);
        if ((z[0] | z[1] | z[2] | z[3]) == 0) {
            bad_mask |= (uint8_t)(1u << lane);
        }
    }
    return bad_mask;
}

void ca_cn04_secp256k1_dbl_jac_a0_8x(ca_cn04_fe8 *X, ca_cn04_fe8 *Y, ca_cn04_fe8 *Z) {
    ca_cn04_fe8 S, M, T, Y2, Y4, X2, twoS, M2, sub;
    fe8_sqr_inl(&Y2, Y, 0);
    fe8_mul_inl(&S, X, &Y2, 0);
    fe8_add_inl(&S, &S, &S); fe8_add_inl(&S, &S, &S); fe8_norm_inl(&S);
    fe8_sqr_inl(&X2, X, 0);
    fe8_add_inl(&M, &X2, &X2); fe8_add_inl(&M, &M, &X2); fe8_norm_inl(&M);
    fe8_sqr_inl(&M2, &M, 0);
    fe8_add_inl(&twoS, &S, &S);
    fe8_sub_inl(&T, &M2, &twoS);
    fe8_sub_inl(&sub, &S, &T);
    fe8_mul_inl(&Y4, &M, &sub, 0);
    fe8_sqr_inl(&Y2, &Y2, 0);
    fe8_add_inl(&Y2, &Y2, &Y2); fe8_add_inl(&Y2, &Y2, &Y2); fe8_add_inl(&Y2, &Y2, &Y2);
    fe8_mul_inl(Z, Y, Z, 0);
    fe8_add_inl(Z, Z, Z); fe8_norm_inl(Z);
    *X = T;
    fe8_sub_inl(Y, &Y4, &Y2);
}

void ca_cn04_secp256k1_dbl_tangent_4m3s_8x(ca_cn04_fe8 *X, ca_cn04_fe8 *N,
                                           ca_cn04_fe8 *Z, ca_cn04_fe8 *L) {
    ca_cn04_fe8 g, v, A, D, E, t1, t2, t3, Xp, Np, Lp, Zp;
    fe8_sqr_inl(&g, N, 1);
    fe8_mul_inl(&v, X, &g, 1);
    fe8_sqr_inl(&A, L, 1);
    fe8_add_inl(&t1, &v, &v);
    fe8_sub_inl(&Xp, &A, &t1);
    fe8_sub_inl(&D, &Xp, &v);
    fe8_sqr_inl(&E, &D, 0);
    fe8_sub_inl(&t1, L, &D);
    fe8_sub_inl(&t2, &t1, &g);
    fe8_add_inl(&t3, &t1, &g); fe8_norm_inl(&t3);
    fe8_mul_inl(&Np, &t2, &t3, 0);
    fe8_add_inl(&t1, &A, &E);
    fe8_sub_inl(&Np, &t1, &Np);
    fe8_mul_inl(&Lp, L, &Np, 1);
    fe8_add_inl(&Lp, &E, &Lp); fe8_norm_inl(&Lp);
    fe8_mul_inl(&Zp, N, Z, 1);
    *X = Xp; *N = Np; *Z = Zp; *L = Lp;
}

void ca_cn04_secp256k1_plane_dbl_4m4s_8x(ca_cn04_fe8 *e, ca_cn04_fe8 *t,
                                         ca_cn04_fe8 *s, ca_cn04_fe8 *eta) {
    ca_cn04_fe8 G, u, tt, ee, F, tp, H, sp, etap, ep, ep_t;
    fe8_mul_inl(&G, s, e, 0);
    fe8_add_inl(&ep_t, e, t); fe8_norm_inl(&ep_t);
    fe8_sqr_inl(&u, &ep_t, 0);
    fe8_sqr_inl(&tt, t, 0);
    fe8_sqr_inl(&ee, e, 0);
    fe8_sub_inl(&F, &G, &u);
    fe8_sqr_inl(&tp, &F, 0);
    fe8_mul_inl(&H, &tt, &F, 0);
    fe8_mul_inl(&sp, &ee, &G, 0);
    fe8_mul_inl(&etap, eta, &F, 0);
    fe8_sub_inl(&ep, &H, &tp);
    fe8_sub_inl(&ep, &ep, &sp);
    *e = ep; *t = tp; *s = sp; *eta = etap;
}

int ca_cn04_secp256k1_selftest(void) {
    ca_cn04_fe8_init();
    const uint64_t gx64[4] = {0x59F2815B16F81798ULL, 0x029BFCDB2DCE28D9ULL, 0x55A06295CE870B07ULL, 0x79BE667EF9DCBBACULL};
    const uint64_t gy64[4] = {0x9C47D08FFB10D4B8ULL, 0xFD17B448A6855419ULL, 0x5DA4FBFC0E1108A8ULL, 0x483ADA7726A3C465ULL};
    const uint64_t exp_x2[4] = {0xABAC09B95C709EE5ULL, 0x5C778E4B8CEF3CA7ULL, 0x3045406E95C07CD8ULL, 0xC6047F9441ED7D6DULL};

    ca_cn04_fe8 X, Y, Z, N, L, X2;
    const uint64_t gx[5] = {
        gx64[0] & MASK52,
        ((gx64[0] >> 52) | (gx64[1] << 12)) & MASK52,
        ((gx64[1] >> 40) | (gx64[2] << 24)) & MASK52,
        ((gx64[2] >> 28) | (gx64[3] << 36)) & MASK52,
        gx64[3] >> 16
    };
    const uint64_t gy[5] = {
        gy64[0] & MASK52,
        ((gy64[0] >> 52) | (gy64[1] << 12)) & MASK52,
        ((gy64[1] >> 40) | (gy64[2] << 24)) & MASK52,
        ((gy64[2] >> 28) | (gy64[3] << 36)) & MASK52,
        gy64[3] >> 16
    };
    for (int i = 0; i < 5; i++) {
        X.v[i] = _mm512_set1_epi64((long long)gx[i]);
        Y.v[i] = _mm512_set1_epi64((long long)gy[i]);
        Z.v[i] = _mm512_set1_epi64(i == 0 ? 1 : 0);
    }
    fe8_add_inl(&N, &Y, &Y); fe8_norm_inl(&N);
    fe8_sqr_inl(&X2, &X, 0);
    fe8_add_inl(&L, &X2, &X2);
    fe8_add_inl(&L, &L, &X2); fe8_norm_inl(&L);

    ca_cn04_fe8 jX = X, jY = Y, jZ = Z;
    ca_cn04_secp256k1_dbl_jac_a0_8x(&jX, &jY, &jZ);
    ca_cn04_fe8 tX = X, tN = N, tZ = Z, tL = L;
    ca_cn04_secp256k1_dbl_tangent_4m3s_8x(&tX, &tN, &tZ, &tL);

    ca_cn04_fe8 jZ2, tZ2, lhs, rhs;
    fe8_sqr_inl(&jZ2, &jZ, 0);
    fe8_sqr_inl(&tZ2, &tZ, 0);
    fe8_mul_inl(&lhs, &jX, &tZ2, 0);
    fe8_mul_inl(&rhs, &tX, &jZ2, 0);
    for (int lane = 0; lane < 8; lane++) {
        uint64_t lo[4], ro[4];
        ca_cn04_fe8_extract_mod_p(lo, &lhs, lane);
        ca_cn04_fe8_extract_mod_p(ro, &rhs, lane);
        if (memcmp(lo, ro, sizeof(lo)) != 0) return -1;
    }

    ca_cn04_fe8 ex;
    for (int i = 0; i < 5; i++) {
        uint64_t limb = 0;
        if (i == 0) limb = exp_x2[0] & MASK52;
        else if (i == 1) limb = ((exp_x2[0] >> 52) | (exp_x2[1] << 12)) & MASK52;
        else if (i == 2) limb = ((exp_x2[1] >> 40) | (exp_x2[2] << 24)) & MASK52;
        else if (i == 3) limb = ((exp_x2[2] >> 28) | (exp_x2[3] << 36)) & MASK52;
        else limb = exp_x2[3] >> 16;
        ex.v[i] = _mm512_set1_epi64((long long)limb);
    }
    fe8_mul_inl(&rhs, &ex, &jZ2, 0);
    uint64_t lo[4], ro[4];
    ca_cn04_fe8_extract_mod_p(lo, &jX, 0);
    ca_cn04_fe8_extract_mod_p(ro, &rhs, 0);
    if (memcmp(lo, ro, sizeof(lo)) != 0) return -2;

    return 0;
}

#endif /* __AVX512IFMA__ && __AVX512VL__ */
