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

void ca_cn04_fe8_norm(ca_cn04_fe8 *a) {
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

void ca_cn04_fe8_add(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b) {
    for (int i = 0; i < 5; i++) r->v[i] = _mm512_add_epi64(a->v[i], b->v[i]);
}

void ca_cn04_fe8_sub(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b_in) {
    ca_cn04_fe8 b = *b_in;
    ca_cn04_fe8_norm(&b);
    for (int i = 0; i < 5; i++)
        r->v[i] = _mm512_sub_epi64(_mm512_add_epi64(a->v[i], g_bias[i]), b.v[i]);
    ca_cn04_fe8_norm(r);
}

void ca_cn04_fe8_mul(ca_cn04_fe8 *r, const ca_cn04_fe8 *a_in, const ca_cn04_fe8 *b_in) {
    ca_cn04_fe8 a = *a_in, b = *b_in;
    ca_cn04_fe8_norm(&a);
    ca_cn04_fe8_norm(&b);
    const __m512i z = _mm512_setzero_si512();
    const __m512i r260 = _mm512_set1_epi64((long long)R260);
    const __m512i mask = _mm512_set1_epi64((long long)MASK52);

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
    /* If c9 != 0 (bit 520 = 2^(2*260)), fold c9 * R260 into ov (which is at bit 260) */
    ov = mlo(ov, c9, r260);

    r->v[0] = t0; r->v[1] = t1; r->v[2] = t2; r->v[3] = t3; r->v[4] = t4;
    ca_cn04_fe8_norm(r);
    /* Fold ov (at bit 260) safely by masking to 52 bits */
    __m512i ov_lo = _mm512_and_si512(ov, mask);
    __m512i ov_hi = _mm512_srli_epi64(ov, 52);
    r->v[0] = mlo(r->v[0], ov_lo, r260);
    r->v[1] = mhi(r->v[1], ov_lo, r260);
    r->v[1] = mlo(r->v[1], ov_hi, r260);
    r->v[2] = mhi(r->v[2], ov_hi, r260);
    ca_cn04_fe8_norm(r);
}

void ca_cn04_fe8_sqr(ca_cn04_fe8 *r, const ca_cn04_fe8 *a) {
    ca_cn04_fe8_mul(r, a, a);
}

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
    ca_cn04_fe8_sub(&t1, nb, na);
    ca_cn04_fe8_mul(&m, li, &t1);
    ca_cn04_fe8_add(&t1, xa, xb);
    ca_cn04_fe8_mul(&w, W, &t1);
    ca_cn04_fe8_sqr(Xo, &m);
    ca_cn04_fe8_sub(Xo, Xo, &w);
    ca_cn04_fe8_add(&t1, Xo, Xo);
    ca_cn04_fe8_sub(&t1, &w, &t1);
    ca_cn04_fe8_mul(&t1, &m, &t1);
    ca_cn04_fe8_add(&t2, na, nb);
    ca_cn04_fe8_mul(&t2, T, &t2);
    ca_cn04_fe8_sub(No, &t1, &t2);
}

void ca_cn04_secp256k1_tree8_8x(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No, ca_cn04_fe8 *Zo,
                                const ca_cn04_fe8 x[8], const ca_cn04_fe8 n[8]) {
    ca_cn04_fe8 one;
    one.v[0] = _mm512_set1_epi64(1);
    one.v[1] = one.v[2] = one.v[3] = one.v[4] = _mm512_setzero_si512();

    ca_cn04_fe8 h1[4], p1_1, p1_2, E1, s1_2, l[4], W1, T1, Z1;
    for (int i = 0; i < 4; i++) ca_cn04_fe8_sub(&h1[i], &x[2 * i + 1], &x[2 * i]);
    ca_cn04_fe8_mul(&p1_1, &h1[0], &h1[1]);
    ca_cn04_fe8_mul(&p1_2, &p1_1, &h1[2]);
    ca_cn04_fe8_mul(&E1, &p1_2, &h1[3]);
    ca_cn04_fe8_mul(&s1_2, &h1[2], &h1[3]);
    ca_cn04_fe8_mul(&l[0], &h1[1], &s1_2);
    ca_cn04_fe8_mul(&l[1], &h1[0], &s1_2);
    ca_cn04_fe8_mul(&l[2], &p1_1, &h1[3]);
    l[3] = p1_2;
    ca_cn04_fe8_sqr(&W1, &E1); ca_cn04_fe8_add(&W1, &W1, &W1); ca_cn04_fe8_add(&W1, &W1, &W1);
    ca_cn04_fe8_mul(&T1, &W1, &E1);
    ca_cn04_fe8_add(&Z1, &E1, &E1);
    ca_cn04_fe8 X1[4], N1[4];
    for (int i = 0; i < 4; i++)
        pair_step(&X1[i], &N1[i], &x[2 * i], &n[2 * i], &x[2 * i + 1], &n[2 * i + 1], &l[i], &W1, &T1);

    ca_cn04_fe8 h2_0, h2_1, E2, W2, T2, Z2, X2[2], N2[2];
    ca_cn04_fe8_sub(&h2_0, &X1[1], &X1[0]);
    ca_cn04_fe8_sub(&h2_1, &X1[3], &X1[2]);
    ca_cn04_fe8_mul(&E2, &h2_0, &h2_1);
    ca_cn04_fe8_sqr(&W2, &E2); ca_cn04_fe8_add(&W2, &W2, &W2); ca_cn04_fe8_add(&W2, &W2, &W2);
    ca_cn04_fe8_mul(&T2, &W2, &E2);
    ca_cn04_fe8_mul(&Z2, &Z1, &E2); ca_cn04_fe8_add(&Z2, &Z2, &Z2);
    pair_step(&X2[0], &N2[0], &X1[0], &N1[0], &X1[1], &N1[1], &h2_1, &W2, &T2);
    pair_step(&X2[1], &N2[1], &X1[2], &N1[2], &X1[3], &N1[3], &h2_0, &W2, &T2);

    ca_cn04_fe8 h3, W3, T3;
    ca_cn04_fe8_sub(&h3, &X2[1], &X2[0]);
    ca_cn04_fe8_sqr(&W3, &h3); ca_cn04_fe8_add(&W3, &W3, &W3); ca_cn04_fe8_add(&W3, &W3, &W3);
    ca_cn04_fe8_mul(&T3, &W3, &h3);
    ca_cn04_fe8_mul(Zo, &Z2, &h3); ca_cn04_fe8_add(Zo, Zo, Zo);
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
    ca_cn04_fe8_sqr(&Y2, Y);
    ca_cn04_fe8_mul(&S, X, &Y2);
    ca_cn04_fe8_add(&S, &S, &S); ca_cn04_fe8_add(&S, &S, &S);
    ca_cn04_fe8_sqr(&X2, X);
    ca_cn04_fe8_add(&M, &X2, &X2); ca_cn04_fe8_add(&M, &M, &X2);
    ca_cn04_fe8_sqr(&M2, &M);
    ca_cn04_fe8_add(&twoS, &S, &S);
    ca_cn04_fe8_sub(&T, &M2, &twoS);
    ca_cn04_fe8_sub(&sub, &S, &T);
    ca_cn04_fe8_mul(&Y4, &M, &sub);
    ca_cn04_fe8_sqr(&Y2, &Y2);
    ca_cn04_fe8_add(&Y2, &Y2, &Y2); ca_cn04_fe8_add(&Y2, &Y2, &Y2); ca_cn04_fe8_add(&Y2, &Y2, &Y2);
    ca_cn04_fe8_mul(Z, Y, Z);
    ca_cn04_fe8_add(Z, Z, Z);
    *X = T;
    ca_cn04_fe8_sub(Y, &Y4, &Y2);
}

void ca_cn04_secp256k1_dbl_tangent_4m3s_8x(ca_cn04_fe8 *X, ca_cn04_fe8 *N,
                                           ca_cn04_fe8 *Z, ca_cn04_fe8 *L) {
    ca_cn04_fe8 g, v, A, D, E, t1, t2, t3, Xp, Np, Lp, Zp;
    ca_cn04_fe8_sqr(&g, N);
    ca_cn04_fe8_mul(&v, X, &g);
    ca_cn04_fe8_sqr(&A, L);
    ca_cn04_fe8_add(&t1, &v, &v);
    ca_cn04_fe8_sub(&Xp, &A, &t1);
    ca_cn04_fe8_sub(&D, &Xp, &v);
    ca_cn04_fe8_sqr(&E, &D);
    ca_cn04_fe8_sub(&t1, L, &D);
    ca_cn04_fe8_sub(&t2, &t1, &g);
    ca_cn04_fe8_add(&t3, &t1, &g);
    ca_cn04_fe8_mul(&Np, &t2, &t3);
    ca_cn04_fe8_add(&t1, &A, &E);
    ca_cn04_fe8_sub(&Np, &t1, &Np);
    ca_cn04_fe8_mul(&Lp, L, &Np);
    ca_cn04_fe8_add(&Lp, &E, &Lp);
    ca_cn04_fe8_mul(&Zp, N, Z);
    *X = Xp; *N = Np; *Z = Zp; *L = Lp;
}

void ca_cn04_secp256k1_plane_dbl_4m4s_8x(ca_cn04_fe8 *e, ca_cn04_fe8 *t,
                                         ca_cn04_fe8 *s, ca_cn04_fe8 *eta) {
    ca_cn04_fe8 G, u, tt, ee, F, tp, H, sp, etap, ep, ep_t;
    ca_cn04_fe8_mul(&G, s, e);
    ca_cn04_fe8_add(&ep_t, e, t);
    ca_cn04_fe8_sqr(&u, &ep_t);
    ca_cn04_fe8_sqr(&tt, t);
    ca_cn04_fe8_sqr(&ee, e);
    ca_cn04_fe8_sub(&F, &G, &u);
    ca_cn04_fe8_sqr(&tp, &F);
    ca_cn04_fe8_mul(&H, &tt, &F);
    ca_cn04_fe8_mul(&sp, &ee, &G);
    ca_cn04_fe8_mul(&etap, eta, &F);
    ca_cn04_fe8_sub(&ep, &H, &tp);
    ca_cn04_fe8_sub(&ep, &ep, &sp);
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
    ca_cn04_fe8_add(&N, &Y, &Y);
    ca_cn04_fe8_sqr(&X2, &X);
    ca_cn04_fe8_add(&L, &X2, &X2);
    ca_cn04_fe8_add(&L, &L, &X2);

    ca_cn04_fe8 jX = X, jY = Y, jZ = Z;
    ca_cn04_secp256k1_dbl_jac_a0_8x(&jX, &jY, &jZ);
    ca_cn04_fe8 tX = X, tN = N, tZ = Z, tL = L;
    ca_cn04_secp256k1_dbl_tangent_4m3s_8x(&tX, &tN, &tZ, &tL);

    ca_cn04_fe8 jZ2, tZ2, lhs, rhs;
    ca_cn04_fe8_sqr(&jZ2, &jZ);
    ca_cn04_fe8_sqr(&tZ2, &tZ);
    ca_cn04_fe8_mul(&lhs, &jX, &tZ2);
    ca_cn04_fe8_mul(&rhs, &tX, &jZ2);
    for (int lane = 0; lane < 8; lane++) {
        uint64_t lo[4], ro[4];
        ca_cn04_fe8_extract_mod_p(lo, &lhs, lane);
        ca_cn04_fe8_extract_mod_p(ro, &rhs, lane);
        if (memcmp(lo, ro, sizeof(lo)) != 0) return -1;
    }

    /* Verify jX == exp_x2 * jZ^2 mod p */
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
    ca_cn04_fe8_mul(&rhs, &ex, &jZ2);
    uint64_t lo[4], ro[4];
    ca_cn04_fe8_extract_mod_p(lo, &jX, 0);
    ca_cn04_fe8_extract_mod_p(ro, &rhs, 0);
    if (memcmp(lo, ro, sizeof(lo)) != 0) return -2;

    return 0;
}

#endif /* __AVX512IFMA__ && __AVX512VL__ */
