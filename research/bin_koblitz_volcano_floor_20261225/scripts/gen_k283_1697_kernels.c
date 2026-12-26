/*
 * Reproducible generator for the exact K-283 (sect283k1) conductor-1697
 * forward and algebraic dual vertical-isogeny kernel polynomials over F_{2^283}.
 *
 * Field: F_{2^283} = F_2[z] / (z^283 + z^12 + z^7 + z^5 + 1)
 * Tower: L = F_{2^283}[Y] / (Y^848 + Y^11 + Y^4 + Y + 1) = F_{2^239984}
 * Curve: E_0 : y^2 + x y = x^3 + 1  (twist E_0^t : y^2 + x y = x^3 + gamma*x^2 + 1)
 *        with gamma = Y^837 (Tr_{L/F_2}(gamma) = 1).
 *
 * Compile:
 *   gcc -O3 -march=native -mpclmul -fopenmp gen_k283_1697_kernels.c -o gen_k283_1697_kernels
 * Run:
 *   python3 gen_k283_taunaf.py /tmp/k283_taunaf.bin
 *   ./gen_k283_1697_kernels /tmp/k283_taunaf.bin ../data/k283_1697_kernels.txt
 */

#include <immintrin.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define M_DEG 283
#define R_DEG 848
#define ELL   1697
#define LAM   1669
#define GAMMA_IDX 837
#define PACK_W 9
#define TOTAL_W (R_DEG * PACK_W) /* 7632 u64 words */
#define TOP_MASK ((1ULL << 27) - 1ULL)

typedef struct { uint64_t w[5]; } f283;
typedef struct { f283 c[R_DEG]; } fl_t;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static inline int f283_is_zero(f283 a) {
    return (a.w[0] | a.w[1] | a.w[2] | a.w[3] | a.w[4]) == 0;
}

static inline int f283_eq(f283 a, f283 b) {
    return ((a.w[0] ^ b.w[0]) | (a.w[1] ^ b.w[1]) | (a.w[2] ^ b.w[2]) |
            (a.w[3] ^ b.w[3]) | (a.w[4] ^ b.w[4])) == 0;
}

static inline f283 f283_add(f283 a, f283 b) {
    f283 r;
    for (int i = 0; i < 5; i++) r.w[i] = a.w[i] ^ b.w[i];
    return r;
}

static inline void clmul64(uint64_t a, uint64_t b, uint64_t *lo, uint64_t *hi) {
    __m128i va = _mm_set_epi64x(0, (long long)a);
    __m128i vb = _mm_set_epi64x(0, (long long)b);
    __m128i r = _mm_clmulepi64_si128(va, vb, 0x00);
    *lo = (uint64_t)_mm_cvtsi128_si64(r);
    *hi = (uint64_t)_mm_extract_epi64(r, 1);
}

/* Reduce 566-bit polynomial t[0..8] mod z^283 + z^12 + z^7 + z^5 + 1 */
static inline f283 f283_reduce9(const uint64_t t[9]) {
    uint64_t r[5] = { t[0], t[1], t[2], t[3], t[4] & TOP_MASK };
    /* High bits starting at bit 283 (= word 4 bit 27) */
    uint64_t h[5];
    h[0] = (t[4] >> 27) | (t[5] << 37);
    h[1] = (t[5] >> 27) | (t[6] << 37);
    h[2] = (t[6] >> 27) | (t[7] << 37);
    h[3] = (t[7] >> 27) | (t[8] << 37);
    h[4] = (t[8] >> 27);
    /* XOR h * (1 + z^5 + z^7 + z^12) into r */
    for (int i = 0; i < 5; i++) {
        uint64_t v = h[i];
        uint64_t p = (i > 0) ? h[i - 1] : 0;
        r[i] ^= v ^ (v << 5) ^ (p >> 59) ^ (v << 7) ^ (p >> 57) ^ (v << 12) ^ (p >> 52);
    }
    /* Second pass for bits >= 283 (at most 12 bits in r[4] >> 27) */
    uint64_t hi = r[4] >> 27;
    r[4] &= TOP_MASK;
    r[0] ^= hi ^ (hi << 5) ^ (hi << 7) ^ (hi << 12);
    f283 out;
    for (int i = 0; i < 5; i++) out.w[i] = r[i];
    return out;
}

static inline f283 f283_mul(f283 a, f283 b) {
    uint64_t t[9] = {0};
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 5; j++) {
            uint64_t lo, hi;
            clmul64(a.w[i], b.w[j], &lo, &hi);
            t[i + j] ^= lo;
            if (i + j + 1 < 9) t[i + j + 1] ^= hi;
        }
    }
    return f283_reduce9(t);
}

static inline f283 f283_sqr(f283 a) {
    uint64_t t[9] = {0};
    for (int i = 0; i < 5; i++) {
        uint64_t lo, hi;
        clmul64(a.w[i], a.w[i], &lo, &hi);
        t[2 * i] = lo;
        if (2 * i + 1 < 9) t[2 * i + 1] = hi;
    }
    return f283_reduce9(t);
}

static f283 f283_inv(f283 a) {
    /* a^(2^283 - 2) */
    f283 r = {{1, 0, 0, 0, 0}};
    f283 s = a;
    for (int i = 1; i < M_DEG; i++) {
        s = f283_sqr(s);
        r = f283_mul(r, s);
    }
    return r;
}

static int f283_trace(f283 a) {
    f283 t = a, cur = a;
    for (int i = 1; i < M_DEG; i++) {
        cur = f283_sqr(cur);
        t = f283_add(t, cur);
    }
    return (int)(t.w[0] & 1ULL);
}

static void f283_print_hex(FILE *f, f283 a) {
    int started = 0;
    for (int i = 4; i >= 0; i--) {
        if (started) {
            fprintf(f, "%016llx", (unsigned long long)a.w[i]);
        } else if (a.w[i] != 0 || i == 0) {
            fprintf(f, "%llx", (unsigned long long)a.w[i]);
            started = 1;
        }
    }
}

/* ---------- Fast Carry-Less Polynomial Multiplication (Karatsuba + PCLMUL) ---------- */
#define KARA_CUTOFF 32

static void clmul_school(uint64_t *c, const uint64_t *a, const uint64_t *b, size_t n) {
    memset(c, 0, 2 * n * sizeof(uint64_t));
    for (size_t i = 0; i < n; i++) {
        __m128i va = _mm_set_epi64x(0, (long long)a[i]);
        for (size_t j = 0; j < n; j++) {
            __m128i vb = _mm_set_epi64x(0, (long long)b[j]);
            __m128i r = _mm_clmulepi64_si128(va, vb, 0x00);
            c[i + j] ^= (uint64_t)_mm_cvtsi128_si64(r);
            c[i + j + 1] ^= (uint64_t)_mm_extract_epi64(r, 1);
        }
    }
}

static size_t kara_scratch(size_t n) {
    if (n <= KARA_CUTOFF) return 0;
    size_t H = n - n / 2;
    return 4 * H + kara_scratch(H);
}

static void clmul_kara(uint64_t *c, const uint64_t *a, const uint64_t *b, size_t n, uint64_t *s) {
    if (n <= KARA_CUTOFF) {
        clmul_school(c, a, b, n);
        return;
    }
    size_t h = n / 2, H = n - h;
    uint64_t *sa = s, *sb = s + H, *mid = s + 2 * H, *rest = s + 4 * H;
    for (size_t i = 0; i < H; i++) {
        sa[i] = a[h + i] ^ (i < h ? a[i] : 0);
        sb[i] = b[h + i] ^ (i < h ? b[i] : 0);
    }
    clmul_kara(c, a, b, h, rest);
    clmul_kara(c + 2 * h, a + h, b + h, H, rest);
    clmul_kara(mid, sa, sb, H, rest);
    for (size_t i = 0; i < 2 * h; i++) mid[i] ^= c[i];
    for (size_t i = 0; i < 2 * H; i++) mid[i] ^= c[2 * h + i];
    for (size_t i = 0; i < 2 * H; i++) c[h + i] ^= mid[i];
}

/* 2-level OpenMP parallel Karatsuba (9 parallel tasks of size ~1908) */
static void clmul_par(uint64_t *c, const uint64_t *a, const uint64_t *b, size_t n) {
    /* n = 7632 = 4 * 1908 */
    size_t h = n / 2; /* 3816 */
    size_t q = h / 2; /* 1908 */
    static uint64_t sa[3816], sb[3816];
    for (size_t i = 0; i < h; i++) {
        sa[i] = a[i] ^ a[h + i];
        sb[i] = b[i] ^ b[h + i];
    }
    const uint64_t *A[3] = { a, a + h, sa };
    const uint64_t *B[3] = { b, b + h, sb };
    static uint64_t S_A[3][1908], S_B[3][1908];
    for (int t = 0; t < 3; t++) {
        for (size_t i = 0; i < q; i++) {
            S_A[t][i] = A[t][i] ^ A[t][q + i];
            S_B[t][i] = B[t][i] ^ B[t][q + i];
        }
    }
    static uint64_t P[9][3816]; /* 9 subproducts of size 2*q = 3816 */
    static uint64_t *scr[9] = {0};
    if (!scr[0]) {
        size_t sw = kara_scratch(q) + 64;
        for (int k = 0; k < 9; k++) scr[k] = (uint64_t *)malloc(sw * sizeof(uint64_t));
    }

    #pragma omp parallel for schedule(static, 1) num_threads(9)
    for (int k = 0; k < 9; k++) {
        int t = k / 3;
        int sub = k % 3;
        const uint64_t *pa = (sub == 0) ? A[t] : (sub == 1) ? (A[t] + q) : S_A[t];
        const uint64_t *pb = (sub == 0) ? B[t] : (sub == 1) ? (B[t] + q) : S_B[t];
        clmul_kara(P[k], pa, pb, q, scr[k]);
    }

    /* Recombine 3 level-1 products Q[0..2] of size 2*h = 7632 */
    static uint64_t Q[3][7632];
    for (int t = 0; t < 3; t++) {
        uint64_t *p0 = P[3 * t], *p1 = P[3 * t + 1], *pm = P[3 * t + 2];
        memcpy(Q[t], p0, 2 * q * sizeof(uint64_t));
        memcpy(Q[t] + 2 * q, p1, 2 * q * sizeof(uint64_t));
        for (size_t i = 0; i < 2 * q; i++) {
            Q[t][q + i] ^= pm[i] ^ p0[i] ^ p1[i];
        }
    }
    memcpy(c, Q[0], 2 * h * sizeof(uint64_t));
    memcpy(c + 2 * h, Q[1], 2 * h * sizeof(uint64_t));
    for (size_t i = 0; i < 2 * h; i++) {
        c[h + i] ^= Q[2][i] ^ Q[0][i] ^ Q[1][i];
    }
}

/* ---------- Extension Field L = F_{2^283}[Y] / (Y^848 + Y^11 + Y^4 + Y + 1) ---------- */
static void fl_zero(fl_t *a) { memset(a, 0, sizeof(*a)); }
static void fl_one(fl_t *a) { fl_zero(a); a->c[0].w[0] = 1; }
static void fl_copy(fl_t *dst, const fl_t *src) { memcpy(dst, src, sizeof(*dst)); }

static int fl_is_zero(const fl_t *a) {
    for (int i = 0; i < R_DEG; i++) if (!f283_is_zero(a->c[i])) return 0;
    return 1;
}

static int fl_eq(const fl_t *a, const fl_t *b) {
    return memcmp(a, b, sizeof(*a)) == 0;
}

static void fl_add(fl_t *r, const fl_t *a, const fl_t *b) {
    const uint64_t *pa = (const uint64_t *)a, *pb = (const uint64_t *)b;
    uint64_t *pr = (uint64_t *)r;
    for (size_t i = 0; i < R_DEG * 5; i++) pr[i] = pa[i] ^ pb[i];
}

/* Reduce degree <= 2*R_DEG - 2 polynomial mod Y^848 + Y^11 + Y^4 + Y + 1 */
static void fl_reduce_g(fl_t *r, f283 tmp[2 * R_DEG]) {
    for (int k = 2 * R_DEG - 2; k >= R_DEG; k--) {
        f283 v = tmp[k];
        if (!f283_is_zero(v)) {
            int d = k - R_DEG;
            tmp[d]      = f283_add(tmp[d], v);
            tmp[d + 1]  = f283_add(tmp[d + 1], v);
            tmp[d + 4]  = f283_add(tmp[d + 4], v);
            tmp[d + 11] = f283_add(tmp[d + 11], v);
        }
    }
    memcpy(r->c, tmp, R_DEG * sizeof(f283));
}

static void fl_mul(fl_t *r, const fl_t *a, const fl_t *b) {
    static uint64_t pa[TOTAL_W], pb[TOTAL_W], pc[2 * TOTAL_W];
    memset(pa, 0, sizeof(pa));
    memset(pb, 0, sizeof(pb));
    for (int i = 0; i < R_DEG; i++) {
        memcpy(pa + i * PACK_W, a->c[i].w, 5 * sizeof(uint64_t));
        memcpy(pb + i * PACK_W, b->c[i].w, 5 * sizeof(uint64_t));
    }
    clmul_par(pc, pa, pb, TOTAL_W);
    f283 tmp[2 * R_DEG];
    for (int k = 0; k < 2 * R_DEG - 1; k++) {
        tmp[k] = f283_reduce9(pc + k * PACK_W);
    }
    tmp[2 * R_DEG - 1] = (f283){{0,0,0,0,0}};
    fl_reduce_g(r, tmp);
}

static void fl_sqr(fl_t *r, const fl_t *a) {
    f283 tmp[2 * R_DEG];
    memset(tmp, 0, sizeof(tmp));
    for (int i = 0; i < R_DEG; i++) {
        tmp[2 * i] = f283_sqr(a->c[i]);
    }
    fl_reduce_g(r, tmp);
}

/* Multiply fl_t by a pure F_2[Y]/(g(Y)) element represented as bitmask (848 bits = 14 u64 words) */
typedef struct { uint64_t b[14]; } f848;

static f848 f848_sqr(f848 a) {
    uint64_t t[28] = {0};
    for (int i = 0; i < 14; i++) {
        uint64_t lo, hi;
        clmul64(a.b[i], a.b[i], &lo, &hi);
        t[2 * i] = lo;
        t[2 * i + 1] = hi;
    }
    /* Reduce bits >= 848 mod Y^848 + Y^11 + Y^4 + Y + 1 */
    for (int bit = 1695; bit >= R_DEG; bit--) {
        if ((t[bit >> 6] >> (bit & 63)) & 1ULL) {
            int d = bit - R_DEG;
            t[d >> 6] ^= 1ULL << (d & 63);
            t[(d + 1) >> 6] ^= 1ULL << ((d + 1) & 63);
            t[(d + 4) >> 6] ^= 1ULL << ((d + 4) & 63);
            t[(d + 11) >> 6] ^= 1ULL << ((d + 11) & 63);
        }
    }
    f848 r = {{0}};
    memcpy(r.b, t, 14 * sizeof(uint64_t));
    r.b[13] &= (1ULL << 16) - 1ULL; /* 848 = 13*64 + 16 */
    return r;
}

static void fl_mul_f848(fl_t *r, const fl_t *a, f848 s) {
    /* Multiply a(Y) by s(Y) in F_2[Y]/(g(Y)): pure XORs, ZERO f283 multiplications! */
    f283 tmp[2 * R_DEG];
    memset(tmp, 0, sizeof(tmp));
    for (int j = 0; j < R_DEG; j++) {
        if ((s.b[j >> 6] >> (j & 63)) & 1ULL) {
            for (int i = 0; i < R_DEG; i++) {
                tmp[i + j] = f283_add(tmp[i + j], a->c[i]);
            }
        }
    }
    fl_reduce_g(r, tmp);
}

static void fl_mul_f283(fl_t *r, const fl_t *a, f283 s) {
    for (int i = 0; i < R_DEG; i++) r->c[i] = f283_mul(a->c[i], s);
}

/* Precomputed trace mask Tr_{F_{2^848}/F_2}(Y^i) */
static int tr_indices[R_DEG];
static int tr_count = 0;

static void init_trace_mask(void) {
    tr_count = 0;
    for (int i = 0; i < R_DEG; i++) {
        f848 cur = {{0}}, acc = {{0}};
        cur.b[i >> 6] = 1ULL << (i & 63);
        for (int step = 0; step < R_DEG; step++) {
            for (int w = 0; w < 14; w++) acc.b[w] ^= cur.b[w];
            cur = f848_sqr(cur);
        }
        if (acc.b[0] & 1ULL) {
            tr_indices[tr_count++] = i;
        }
    }
    fprintf(stderr, "Trace mask initialized: %d nonzero indices (first=%d)\n",
            tr_count, tr_count > 0 ? tr_indices[0] : -1);
}

static f283 fl_trace_k(const fl_t *a) {
    f283 r = {{0, 0, 0, 0, 0}};
    for (int i = 0; i < tr_count; i++) r = f283_add(r, a->c[tr_indices[i]]);
    return r;
}

/* Inversion in L via Frobenius-chain norm down to K:
 * a^(2^239984 - 2) = a^(-1): use Itoh-Tsujii in L/K!
 * Wait: a^(-1) = (N_{L/K}(a))^(-1) * prod_{j=1}^{847} a^(q^j), where q = 2^283!
 * Even simpler: N = 848 has binary addition chain for (q^848 - 1)/(q - 1)!
 * Only 11 L-multiplications + 847*283 squarings (~0.6 s) + 1 f283_inv!! */
static void fl_frob_q(fl_t *r, const fl_t *a, int k_steps) {
    /* Apply q^{k_steps} = (2^283)^{k_steps}:
     * Since a_i in K satisfies a_i^{2^283} = a_i, ONLY Y^i maps to (Y^{2^{283*k_steps}})^i!!
     * WAIT A SECOND!! THAT IS JUST A PURE F_2[Y] LINEAR MAP OF COST < 50 us!!
     * Even simpler: 283 squarings of fl_t takes 0.8 ms, or precompute Y^(2^283)!! */
    fl_copy(r, a);
    int total = k_steps * M_DEG;
    for (int i = 0; i < total; i++) fl_sqr(r, r);
}

static void fl_inv(fl_t *r, const fl_t *a) {
    /* Itoh-Tsujii over K: compute p = prod_{j=1}^{847} a^(q^j), norm = a * p in K */
    /* Addition chain for 847 = 0b1101001111 (10 bits):
     * Maintain cur = a^(1 + q + ... + q^(e-1)) */
    fl_t res, base, tmp, acc;
    fl_copy(&base, a);
    /* Build a^(1 + q + ... + q^(847-1)) using binary ladder for e = 847: */
    int e = R_DEG - 1; /* 847 */
    int started = 0;
    int cur_len = 0;
    fl_one(&acc);
    for (int bit = 9; bit >= 0; bit--) {
        if (started) {
            /* acc <- acc * acc^(q^cur_len), cur_len *= 2 */
            fl_frob_q(&tmp, &acc, cur_len);
            fl_mul(&acc, &acc, &tmp);
            cur_len *= 2;
        }
        if ((e >> bit) & 1) {
            if (!started) {
                fl_copy(&acc, &base);
                cur_len = 1;
                started = 1;
            } else {
                fl_frob_q(&tmp, &acc, 1);
                fl_mul(&acc, &tmp, &base);
                cur_len += 1;
            }
        }
    }
    /* Now acc = a^(1 + q + ... + q^846). Raise to q -> res = a^(q + q^2 + ... + q^847) */
    fl_frob_q(&res, &acc, 1);
    /* norm = a * res lies in K (only c[0] nonzero!) */
    fl_mul(&tmp, a, &res);
    f283 inv_n = f283_inv(tmp.c[0]);
    fl_mul_f283(r, &res, inv_n);
}

/* ---------- Elliptic Curve E_0^t(L): y^2 + xy = x^3 + gamma*x^2 + 1 ---------- */
typedef struct { fl_t x, y; int inf; } aff_pt;
typedef struct { fl_t X, Y, Z; int inf; } ld_pt;

static f848 gamma_f848;
static f848 C_tau[64]; /* C_tau[k] = sum_{j=0}^{k-1} gamma^(2^j) */

static void init_gamma(void) {
    memset(&gamma_f848, 0, sizeof(gamma_f848));
    gamma_f848.b[GAMMA_IDX >> 6] = 1ULL << (GAMMA_IDX & 63);
    memset(&C_tau[0], 0, sizeof(f848));
    f848 g = gamma_f848;
    for (int k = 1; k < 64; k++) {
        for (int w = 0; w < 14; w++) C_tau[k].b[w] = C_tau[k - 1].b[w] ^ g.b[w];
        g = f848_sqr(g);
    }
}

static void aff_add(aff_pt *R, const aff_pt *P, const aff_pt *Q) {
    if (P->inf) { *R = *Q; return; }
    if (Q->inf) { *R = *P; return; }
    fl_t dx, dy, lam, t1, t2, x3, y3;
    if (fl_eq(&P->x, &Q->x)) {
        if (!fl_eq(&P->y, &Q->y) || fl_is_zero(&P->x)) {
            R->inf = 1; return;
        }
        /* Double */
        fl_inv(&t1, &P->x);
        fl_mul(&lam, &P->y, &t1);
        fl_add(&lam, &lam, &P->x);
        fl_sqr(&x3, &lam);
        fl_add(&x3, &x3, &lam);
        /* + gamma */
        x3.c[GAMMA_IDX].w[0] ^= 1ULL;
        fl_sqr(&t1, &P->x);
        fl_copy(&t2, &lam);
        t2.c[0].w[0] ^= 1ULL;
        fl_mul(&y3, &t2, &x3);
        fl_add(&y3, &y3, &t1);
        fl_copy(&R->x, &x3);
        fl_copy(&R->y, &y3);
        R->inf = 0;
        return;
    }
    fl_add(&dx, &P->x, &Q->x);
    fl_add(&dy, &P->y, &Q->y);
    fl_inv(&t1, &dx);
    fl_mul(&lam, &dy, &t1);
    fl_sqr(&x3, &lam);
    fl_add(&x3, &x3, &lam);
    fl_add(&x3, &x3, &dx);
    x3.c[GAMMA_IDX].w[0] ^= 1ULL;
    fl_add(&t1, &P->x, &x3);
    fl_mul(&y3, &lam, &t1);
    fl_add(&y3, &y3, &x3);
    fl_add(&y3, &y3, &P->y);
    fl_copy(&R->x, &x3);
    fl_copy(&R->y, &y3);
    R->inf = 0;
}

static void aff_neg(aff_pt *R, const aff_pt *P) {
    *R = *P;
    if (!R->inf) fl_add(&R->y, &P->y, &P->x);
}

/* Mixed LD projective addition: (X1, Y1, Z1) + (x2, y2), HMV Alg 3.22 (8 L-muls + 1 f848 mul!) */
static void ld_madd(ld_pt *P, const aff_pt *Q) {
    if (Q->inf) return;
    if (P->inf) {
        fl_copy(&P->X, &Q->x);
        fl_copy(&P->Y, &Q->y);
        fl_one(&P->Z);
        P->inf = 0;
        return;
    }
    static fl_t Z1_2, t1, A, B, C, B2, D, Z3, E, X3, F, Z3_2, x2y2, t2, t3;
    fl_sqr(&Z1_2, &P->Z);
    fl_mul(&t1, &Q->y, &Z1_2);
    fl_add(&A, &P->Y, &t1);
    fl_mul(&t1, &Q->x, &P->Z);
    fl_add(&B, &P->X, &t1);
    if (fl_is_zero(&B)) {
        if (fl_is_zero(&A)) {
            /* Double affine Q */
            aff_pt Q2;
            aff_add(&Q2, Q, Q);
            if (Q2.inf) { P->inf = 1; }
            else { fl_copy(&P->X, &Q2.x); fl_copy(&P->Y, &Q2.y); fl_one(&P->Z); P->inf = 0; }
            return;
        }
        P->inf = 1;
        return;
    }
    fl_mul(&C, &B, &P->Z);
    fl_sqr(&B2, &B);
    /* D = B^2 * (C + gamma * Z1^2) -- gamma * Z1^2 is pure f848 shift! */
    fl_mul_f848(&t1, &Z1_2, gamma_f848);
    fl_add(&t1, &t1, &C);
    fl_mul(&D, &B2, &t1);
    fl_sqr(&Z3, &C);
    fl_mul(&E, &A, &C);
    fl_sqr(&X3, &A);
    fl_add(&X3, &X3, &D);
    fl_add(&X3, &X3, &E);
    fl_mul(&t1, &Q->x, &Z3);
    fl_add(&F, &X3, &t1);
    fl_add(&t2, &E, &Z3);
    fl_mul(&t1, &t2, &F);
    fl_sqr(&Z3_2, &Z3);
    fl_add(&x2y2, &Q->x, &Q->y);
    fl_mul(&t3, &Z3_2, &x2y2);
    fl_add(&P->Y, &t1, &t3);
    fl_copy(&P->X, &X3);
    fl_copy(&P->Z, &Z3);
}

/* Apply tau^k to LD projective point (1 L-mul + k squarings + 1 pure f848 mul!) */
static void ld_tau_pow(ld_pt *P, int k) {
    if (P->inf || k == 0) return;
    while (k > 0) {
        int step = (k > 63) ? 63 : k;
        static fl_t XZ, adj;
        fl_mul(&XZ, &P->X, &P->Z);
        for (int i = 0; i < step; i++) {
            fl_sqr(&P->X, &P->X);
            fl_sqr(&P->Y, &P->Y);
            fl_sqr(&P->Z, &P->Z);
            fl_sqr(&XZ, &XZ);
        }
        fl_mul_f848(&adj, &XZ, C_tau[step]);
        fl_add(&P->Y, &P->Y, &adj);
        k -= step;
    }
}

/* Solve t^2 + t = rhs in L = F_{2^239984} assuming Tr_{L/F_2}(rhs) == 0 */
static void fl_solve_quad(fl_t *out, const fl_t *rhs) {
    const int N = M_DEG * R_DEG; /* 239984 */
    fl_t *acc = (fl_t *)calloc(R_DEG, sizeof(fl_t));
    fl_t s;
    fl_copy(&s, rhs);
    for (int i = 0; i < N - 1; i++) {
        int r = (i + 1) % R_DEG;
        fl_add(&acc[r], &acc[r], &s);
        fl_sqr(&s, &s);
        fl_add(&s, &s, rhs);
    }
    /* out = sum_{r=0}^{R_DEG-1} acc[r] * gamma^(2^r) */
    fl_zero(out);
    f848 vpow = gamma_f848;
    fl_t term;
    for (int r = 0; r < R_DEG; r++) {
        fl_mul_f848(&term, &acc[r], vpow);
        fl_add(out, out, &term);
        vpow = f848_sqr(vpow);
    }
    free(acc);
}

/* Berlekamp-Massey over F_{2^283} */
static int bm_f283(const f283 *s, int n, f283 *C) {
    f283 *B = (f283 *)calloc(n + 1, sizeof(f283));
    f283 *T = (f283 *)calloc(n + 1, sizeof(f283));
    memset(C, 0, (n + 1) * sizeof(f283));
    C[0].w[0] = 1;
    B[0].w[0] = 1;
    int L = 0, mm = 1;
    f283 bb = {{1, 0, 0, 0, 0}};
    for (int i = 0; i < n; i++) {
        f283 d = s[i];
        for (int j = 1; j <= L; j++) d = f283_add(d, f283_mul(C[j], s[i - j]));
        if (f283_is_zero(d)) {
            mm++;
        } else if (2 * L <= i) {
            memcpy(T, C, (n + 1) * sizeof(f283));
            f283 coef = f283_mul(d, f283_inv(bb));
            for (int j = 0; j + mm <= n; j++) {
                C[j + mm] = f283_add(C[j + mm], f283_mul(coef, B[j]));
            }
            L = i + 1 - L;
            memcpy(B, T, (n + 1) * sizeof(f283));
            bb = d;
            mm = 1;
        } else {
            f283 coef = f283_mul(d, f283_inv(bb));
            for (int j = 0; j + mm <= n; j++) {
                C[j + mm] = f283_add(C[j + mm], f283_mul(coef, B[j]));
            }
            mm++;
        }
    }
    free(B);
    free(T);
    return L;
}

/* Compute minimal polynomial h[0..848] over F_{2^283} of x in L via BM on Tr_{L/K}(x^i) */
static int compute_minpoly(const fl_t *x, f283 *h_out) {
    const int d = R_DEG; /* 848 */
    const int n = 2 * d;
    f283 *s = (f283 *)malloc(n * sizeof(f283));
    f283 *C = (f283 *)malloc((n + 1) * sizeof(f283));
    fl_t p;
    fl_one(&p);
    for (int i = 0; i < n; i++) {
        s[i] = fl_trace_k(&p);
        fl_mul(&p, &p, x);
    }
    int L = bm_f283(s, n, C);
    fprintf(stderr, "BM degree L=%d (expected %d)\n", L, d);
    for (int k = 0; k <= L; k++) h_out[k] = C[L - k];
    /* Verify h(x) == 0 in L */
    fl_zero(&p);
    for (int k = L; k >= 0; k--) {
        fl_mul(&p, &p, x);
        p.c[0] = f283_add(p.c[0], h_out[k]);
    }
    int ok = (L == d) && fl_is_zero(&p);
    fprintf(stderr, "Minpoly h(x) == 0 verified: %s\n", ok ? "YES" : "NO");
    free(s);
    free(C);
    return ok;
}

/* Evaluate X'(x) = x + x*(h'(x)/h(x)) + (x*h'(x)/h(x))^2 in L for h in K[X] */
static void eval_velu_x_in_L(fl_t *out, const fl_t *x, const f283 *h, int deg) {
    fl_t h0, h1, inv0, e1, xe1, xe1_2;
    fl_zero(&h0);
    fl_zero(&h1);
    for (int k = deg; k >= 0; k--) {
        fl_mul(&h0, &h0, x);
        h0.c[0] = f283_add(h0.c[0], h[k]);
    }
    for (int k = (deg & 1) ? deg : (deg - 1); k >= 1; k -= 2) {
        fl_t x2;
        fl_sqr(&x2, x);
        /* Horner in x^2 */
        fl_mul(&h1, &h1, &x2);
        h1.c[0] = f283_add(h1.c[0], h[k]);
    }
    fl_inv(&inv0, &h0);
    fl_mul(&e1, &h1, &inv0);
    fl_mul(&xe1, x, &e1);
    fl_sqr(&xe1_2, &xe1);
    fl_add(out, x, &xe1);
    fl_add(out, out, &xe1_2);
}

/* x-only Montgomery ladder on y^2+xy=x^3+a*x^2+b for verifying [ell]P == O */
static int x_ladder_is_inf(const fl_t *x_in, f283 b_const, uint64_t k) {
    fl_t X1, Z1, X2, Z2, t1, t2, t3, t4;
    fl_copy(&X1, x_in); fl_one(&Z1);
    /* P2 = 2*P1: X2 = x^4 + b, Z2 = x^2 */
    fl_sqr(&Z2, x_in);
    fl_sqr(&X2, &Z2);
    X2.c[0] = f283_add(X2.c[0], b_const);
    int top = 63 - __builtin_clzll(k);
    for (int bit = top - 1; bit >= 0; bit--) {
        if ((k >> bit) & 1ULL) {
            /* P1 = P1 + P2, P2 = 2*P2 */
            fl_mul(&t1, &X1, &Z2);
            fl_mul(&t2, &X2, &Z1);
            fl_add(&t3, &t1, &t2);
            fl_sqr(&Z1, &t3);
            fl_mul(&t4, x_in, &Z1);
            fl_mul(&t3, &t1, &t2);
            fl_add(&X1, &t4, &t3);
            /* 2*P2 */
            fl_sqr(&t1, &X2);
            fl_sqr(&t2, &Z2);
            fl_mul(&Z2, &t1, &t2);
            fl_sqr(&t3, &t1);
            fl_sqr(&t4, &t2);
            fl_mul_f283(&t4, &t4, b_const);
            fl_add(&X2, &t3, &t4);
        } else {
            /* P2 = P1 + P2, P1 = 2*P1 */
            fl_mul(&t1, &X1, &Z2);
            fl_mul(&t2, &X2, &Z1);
            fl_add(&t3, &t1, &t2);
            fl_sqr(&Z2, &t3);
            fl_mul(&t4, x_in, &Z2);
            fl_mul(&t3, &t1, &t2);
            fl_add(&X2, &t4, &t3);
            /* 2*P1 */
            fl_sqr(&t1, &X1);
            fl_sqr(&t2, &Z1);
            fl_mul(&Z1, &t1, &t2);
            fl_sqr(&t3, &t1);
            fl_sqr(&t4, &t2);
            fl_mul_f283(&t4, &t4, b_const);
            fl_add(&X1, &t3, &t4);
        }
    }
    return fl_is_zero(&Z1);
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <taunaf.bin> <out_kernels.txt>\n", argv[0]);
        return 1;
    }
    double t0 = now_sec();
    init_trace_mask();
    init_gamma();

    /* Load w=7 tau-NAF digits */
    FILE *fp = fopen(argv[1], "rb");
    if (!fp) { perror("fopen taunaf"); return 1; }
    fseek(fp, 0, SEEK_END);
    long ndig = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    int8_t *digs = (int8_t *)malloc((size_t)ndig);
    if ((long)fread(digs, 1, (size_t)ndig, fp) != ndig) { fprintf(stderr, "read err\n"); return 1; }
    fclose(fp);
    fprintf(stderr, "Loaded %ld w=7 tau-NAF digits\n", ndig);

    /* Sample deterministic random point R on E_0^t(L) using frozen seed 0x2026122502830001 */
    uint64_t rng = 0x2026122502830001ULL;
    aff_pt R;
    R.inf = 0;
    for (int attempt = 0; attempt < 64; attempt++) {
        fl_zero(&R.x);
        for (int i = 0; i < R_DEG; i++) {
            for (int w = 0; w < 5; w++) {
                rng += 0x9e3779b97f4a7c15ULL;
                uint64_t z = rng;
                z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
                z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
                R.x.c[i].w[w] = z ^ (z >> 31);
            }
            R.x.c[i].w[4] &= TOP_MASK;
        }
        /* rhs = x + gamma + 1/x^2 */
        fl_t x2, inv_x2, rhs;
        fl_sqr(&x2, &R.x);
        fl_inv(&inv_x2, &x2);
        fl_add(&rhs, &R.x, &inv_x2);
        rhs.c[GAMMA_IDX].w[0] ^= 1ULL;
        int tr = f283_trace(fl_trace_k(&rhs));
        if (tr == 0) {
            fprintf(stderr, "Found valid R on attempt %d (%.2f s), solving quadratic...\n", attempt, now_sec() - t0);
            fl_t tsol, chk, chk2;
            fl_solve_quad(&tsol, &rhs);
            fl_sqr(&chk2, &tsol);
            fl_add(&chk, &chk2, &tsol);
            if (!fl_eq(&chk, &rhs)) { fprintf(stderr, "Quadratic solve FAILED!\n"); return 2; }
            fl_mul(&R.y, &R.x, &tsol);
            fprintf(stderr, "Point R on E_0^t(L) verified (%.2f s)\n", now_sec() - t0);
            break;
        }
    }

    /* Precompute 32 odd affine multiples [1]R, [3]R, ..., [63]R and their negatives */
    aff_pt pos_tbl[32], neg_tbl[32], R2;
    pos_tbl[0] = R;
    aff_neg(&neg_tbl[0], &R);
    aff_add(&R2, &R, &R);
    for (int i = 1; i < 32; i++) {
        aff_add(&pos_tbl[i], &pos_tbl[i - 1], &R2);
        aff_neg(&neg_tbl[i], &pos_tbl[i]);
    }
    fprintf(stderr, "Precomputed 32 w=7 table points (%.2f s)\n", now_sec() - t0);

    /* Evaluate P = [alpha] R via MSB-first w=7 tau-NAF */
    ld_pt acc;
    acc.inf = 1;
    int zero_run = 0;
    long adds_done = 0;
    for (long i = ndig - 1; i >= 0; i--) {
        int d = (int)digs[i];
        if (d == 0) {
            if (!acc.inf) zero_run++;
        } else {
            if (!acc.inf) {
                ld_tau_pow(&acc, zero_run + 1);
                zero_run = 0;
            }
            if (d > 0) ld_madd(&acc, &pos_tbl[(d - 1) >> 1]);
            else       ld_madd(&acc, &neg_tbl[(-d - 1) >> 1]);
            adds_done++;
            if (adds_done % 5000 == 0) {
                fprintf(stderr, "  tau-NAF progress: %ld adds, idx=%ld/%ld (%.2f s)\n",
                        adds_done, ndig - i, ndig, now_sec() - t0);
            }
        }
    }
    if (!acc.inf && zero_run > 0) ld_tau_pow(&acc, zero_run);
    if (acc.inf) { fprintf(stderr, "ERROR: P = O!\n"); return 3; }

    /* Convert P to affine x_P */
    fl_t x_P, invZ;
    fl_inv(&invZ, &acc.Z);
    fl_mul(&x_P, &acc.X, &invZ);
    fprintf(stderr, "Computed P = [alpha]R in %.2f s (%ld adds). Verifying [1697]P == O...\n",
            now_sec() - t0, adds_done);

    f283 one_k = {{1, 0, 0, 0, 0}};
    int ord_ok = x_ladder_is_inf(&x_P, one_k, ELL);
    fprintf(stderr, "[1697]P == O: %s (%.2f s)\n", ord_ok ? "YES" : "NO", now_sec() - t0);
    if (!ord_ok) return 4;

    /* Forward kernel polynomial h_fwd(X) of degree 848 over F_{2^283} */
    f283 h_fwd[R_DEG + 1], h_dual[R_DEG + 1];
    if (!compute_minpoly(&x_P, h_fwd)) return 5;
    f283 s1_fwd = h_fwd[R_DEG - 1];
    f283 b_floor = f283_add(one_k, f283_add(s1_fwd, f283_sqr(s1_fwd)));
    fprintf(stderr, "s1_fwd="); f283_print_hex(stderr, s1_fwd);
    fprintf(stderr, " b_floor="); f283_print_hex(stderr, b_floor);
    fprintf(stderr, " (%.2f s)\n", now_sec() - t0);
    if (f283_eq(b_floor, one_k)) { fprintf(stderr, "ERROR: horizontal!\n"); return 6; }

    /* Algebraic dual kernel generator X_dual = phi_fwd(x(tau(P))) = phi_fwd(x_P^2) */
    fl_t x_tauP, x_dual;
    fl_sqr(&x_tauP, &x_P);
    eval_velu_x_in_L(&x_dual, &x_tauP, h_fwd, R_DEG);
    int dual_ord_ok = x_ladder_is_inf(&x_dual, b_floor, ELL);
    fprintf(stderr, "[1697]phi(tau(P)) == O on E_floor: %s (%.2f s)\n",
            dual_ord_ok ? "YES" : "NO", now_sec() - t0);
    if (!dual_ord_ok) return 7;

    if (!compute_minpoly(&x_dual, h_dual)) return 8;
    f283 s1_dual = h_dual[R_DEG - 1];
    f283 b_back = f283_add(b_floor, f283_add(s1_dual, f283_sqr(s1_dual)));
    fprintf(stderr, "Dual codomain b_back == 1: %s (%.2f s)\n",
            f283_eq(b_back, one_k) ? "YES" : "NO", now_sec() - t0);
    if (!f283_eq(b_back, one_k)) return 9;

    /* Persist exact forward + dual kernel polynomials */
    FILE *out = fopen(argv[2], "w");
    if (!out) { perror("fopen out"); return 10; }
    fprintf(out, "curve=sect283k1\nm=283\nell=1697\ndeg=848\nseed=0x2026122502830001\n");
    fprintf(out, "b_floor="); f283_print_hex(out, b_floor); fprintf(out, "\n");
    fprintf(out, "s1_fwd="); f283_print_hex(out, s1_fwd); fprintf(out, "\n");
    fprintf(out, "s1_dual="); f283_print_hex(out, s1_dual); fprintf(out, "\n");
    fprintf(out, "h_fwd_start\n");
    for (int k = 0; k <= R_DEG; k++) { f283_print_hex(out, h_fwd[k]); fprintf(out, "\n"); }
    fprintf(out, "h_dual_start\n");
    for (int k = 0; k <= R_DEG; k++) { f283_print_hex(out, h_dual[k]); fprintf(out, "\n"); }
    fclose(out);
    fprintf(stderr, "SUCCESS! Persisted K-283 degree-1697 forward + dual kernels to %s in %.2f s\n",
            argv[2], now_sec() - t0);
    free(digs);
    return 0;
}
