#ifndef EC_WIEDEMANN_CORE_H
#define EC_WIEDEMANN_CORE_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>
#include <time.h>

typedef unsigned __int128 u128;

typedef struct {
    uint64_t ec_adds;
    uint64_t fp_muls;
    uint64_t fp_invs;
    uint64_t fn_muls;
    uint64_t hash_probes;
} OpStats;

static inline double now_ms(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}

static inline uint64_t splitmix64(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline uint64_t hash_u64(uint64_t x)
{
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint64_t mod_add(uint64_t a, uint64_t b, uint64_t m)
{
    uint64_t s = a + b;
    return (s >= m || s < a) ? (s - m) : s;
}

static inline uint64_t mod_sub(uint64_t a, uint64_t b, uint64_t m)
{
    return (a >= b) ? (a - b) : (m - (b - a));
}

static inline uint64_t mod_neg(uint64_t a, uint64_t m) { return (a == 0) ? 0 : (m - a); }

static inline uint64_t mod_mul(uint64_t a, uint64_t b, uint64_t m)
{
    return (uint64_t)(((u128)a * (u128)b) % (u128)m);
}

static inline uint64_t mod_pow(uint64_t base, uint64_t exp, uint64_t m)
{
    uint64_t res = 1 % m;
    uint64_t cur = base % m;
    while (exp > 0) {
        if (exp & 1ULL) res = mod_mul(res, cur, m);
        cur = mod_mul(cur, cur, m);
        exp >>= 1;
    }
    return res;
}

static inline uint64_t mod_inv(uint64_t a, uint64_t m)
{
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        int64_t tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    assert(r == 1);
    if (t < 0) t += (int64_t)m;
    return (uint64_t)t;
}

static inline int mod_sqrt(uint64_t a, uint64_t p, uint64_t *out)
{
    a %= p;
    if (a == 0) {
        *out = 0;
        return 1;
    }
    if (mod_pow(a, (p - 1) >> 1, p) != 1) return 0;
    if ((p & 3ULL) == 3ULL) {
        *out = mod_pow(a, (p + 1) >> 2, p);
        return 1;
    }
    uint64_t q = p - 1, s = 0;
    while ((q & 1ULL) == 0) {
        q >>= 1;
        s++;
    }
    uint64_t z = 2;
    while (mod_pow(z, (p - 1) >> 1, p) != p - 1) z++;
    uint64_t m = s;
    uint64_t c = mod_pow(z, q, p);
    uint64_t t = mod_pow(a, q, p);
    uint64_t r = mod_pow(a, (q + 1) >> 1, p);
    while (t != 1) {
        uint64_t i = 1, t2 = mod_mul(t, t, p);
        while (t2 != 1) {
            t2 = mod_mul(t2, t2, p);
            i++;
        }
        uint64_t b = mod_pow(c, 1ULL << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    *out = r;
    return 1;
}

typedef struct {
    uint64_t x;
    uint64_t y;
    int inf;
} ECPoint;

static inline ECPoint ec_inf(void)
{
    ECPoint P = {0, 0, 1};
    return P;
}

static inline ECPoint ec_neg(ECPoint P, uint64_t p)
{
    if (P.inf) return P;
    ECPoint R = {P.x, mod_neg(P.y, p), 0};
    return R;
}

static inline int ec_eq(ECPoint P, ECPoint Q)
{
    if (P.inf && Q.inf) return 1;
    if (P.inf != Q.inf) return 0;
    return (P.x == Q.x && P.y == Q.y);
}

static inline int ec_on_curve(ECPoint P, uint64_t a, uint64_t b, uint64_t p)
{
    if (P.inf) return 1;
    uint64_t lhs = mod_mul(P.y, P.y, p);
    uint64_t x2 = mod_mul(P.x, P.x, p);
    uint64_t rhs = mod_add(mod_mul(mod_add(x2, a, p), P.x, p), b, p);
    return lhs == rhs;
}

static inline ECPoint ec_add_single(ECPoint P, ECPoint Q, uint64_t a, uint64_t p, OpStats *st)
{
    if (P.inf) return Q;
    if (Q.inf) return P;
    if (st) st->ec_adds++;
    uint64_t lam;
    if (P.x == Q.x) {
        if (mod_add(P.y, Q.y, p) == 0) return ec_inf();
        uint64_t num = mod_add(mod_mul(3, mod_mul(P.x, P.x, p), p), a, p);
        uint64_t den = mod_add(P.y, P.y, p);
        lam = mod_mul(num, mod_inv(den, p), p);
        if (st) {
            st->fp_muls += 3;
            st->fp_invs += 1;
        }
    } else {
        uint64_t num = mod_sub(Q.y, P.y, p);
        uint64_t den = mod_sub(Q.x, P.x, p);
        lam = mod_mul(num, mod_inv(den, p), p);
        if (st) {
            st->fp_muls += 1;
            st->fp_invs += 1;
        }
    }
    uint64_t x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), P.x, p), Q.x, p);
    uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(P.x, x3, p), p), P.y, p);
    if (st) st->fp_muls += 2;
    ECPoint R = {x3, y3, 0};
    return R;
}

static inline ECPoint ec_scalar_mul(uint64_t k, ECPoint P, uint64_t a, uint64_t p, OpStats *st)
{
    ECPoint R = ec_inf();
    ECPoint Q = P;
    while (k > 0) {
        if (k & 1ULL) R = ec_add_single(R, Q, a, p, st);
        Q = ec_add_single(Q, Q, a, p, st);
        k >>= 1;
    }
    return R;
}

/* Montgomery batch addition: R[i] = P[i] + Q[i] for i = 0..cnt-1 using 1 modular inverse total! */
static inline void ec_add_batch(const ECPoint *P, const ECPoint *Q, ECPoint *R, int cnt, uint64_t a,
                                uint64_t p, OpStats *st)
{
    if (cnt <= 0) return;
    uint64_t den[512], pref[512];
    assert(cnt <= 512);
    int nz_idx[512];
    int nz = 0;

    for (int i = 0; i < cnt; i++) {
        if (P[i].inf || Q[i].inf) continue;
        if (P[i].x == Q[i].x) {
            if (mod_add(P[i].y, Q[i].y, p) == 0) continue;
            den[i] = mod_add(P[i].y, P[i].y, p);
        } else {
            den[i] = mod_sub(Q[i].x, P[i].x, p);
        }
        pref[nz] = (nz == 0) ? den[i] : mod_mul(pref[nz - 1], den[i], p);
        nz_idx[nz] = i;
        nz++;
    }
    if (st && nz > 1) st->fp_muls += (uint64_t)(nz - 1);

    uint64_t inv_all = 0;
    if (nz > 0) {
        inv_all = mod_inv(pref[nz - 1], p);
        if (st) st->fp_invs += 1;
    }

    uint64_t inv_den[512];
    for (int k = nz - 1; k >= 0; k--) {
        int idx = nz_idx[k];
        if (k > 0) {
            inv_den[idx] = mod_mul(inv_all, pref[k - 1], p);
            inv_all = mod_mul(inv_all, den[idx], p);
            if (st) st->fp_muls += 2;
        } else {
            inv_den[idx] = inv_all;
        }
    }

    for (int i = 0; i < cnt; i++) {
        if (P[i].inf) {
            R[i] = Q[i];
            continue;
        }
        if (Q[i].inf) {
            R[i] = P[i];
            continue;
        }
        if (st) st->ec_adds++;
        if (P[i].x == Q[i].x && mod_add(P[i].y, Q[i].y, p) == 0) {
            R[i] = ec_inf();
            continue;
        }
        uint64_t num;
        if (P[i].x == Q[i].x) {
            num = mod_add(mod_mul(3, mod_mul(P[i].x, P[i].x, p), p), a, p);
            if (st) st->fp_muls += 2;
        } else {
            num = mod_sub(Q[i].y, P[i].y, p);
        }
        uint64_t lam = mod_mul(num, inv_den[i], p);
        uint64_t x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), P[i].x, p), Q[i].x, p);
        uint64_t y3 = mod_sub(mod_mul(lam, mod_sub(P[i].x, x3, p), p), P[i].y, p);
        if (st) st->fp_muls += 3;
        R[i].x = x3;
        R[i].y = y3;
        R[i].inf = 0;
    }
}

/* ================= SPARSE MATRIX & WIEDEMANN OVER F_n ================= */

typedef struct {
    int nnz;
    int col[8];
    uint64_t val[8];
    uint64_t rhs_u; /* coefficient of G */
    uint64_t rhs_v; /* coefficient of Q (for single-target cold 2-LP) */
} SparseRow;

static inline void row_add_term(SparseRow *r, int col, uint64_t val, uint64_t n)
{
    val %= n;
    if (val == 0) return;
    for (int i = 0; i < r->nnz; i++) {
        if (r->col[i] == col) {
            r->val[i] = mod_add(r->val[i], val, n);
            if (r->val[i] == 0) {
                r->col[i] = r->col[r->nnz - 1];
                r->val[i] = r->val[r->nnz - 1];
                r->nnz--;
            }
            return;
        }
    }
    assert(r->nnz < 8);
    r->col[r->nnz] = col;
    r->val[r->nnz] = val;
    r->nnz++;
}

/* Berlekamp-Massey over prime field F_n:
 * Given sequence s[0..len-1], outputs connection polynomial C[0..L] with C[0] = 1
 * such that sum_{j=0}^L C[j] * s[t - j] == 0 (mod n) for all t >= L.
 * Returns degree L. */
static int berlekamp_massey_fn(const uint64_t *s, int len, uint64_t n, uint64_t *C_out, OpStats *st)
{
    uint64_t *C = (uint64_t *)calloc((size_t)(len + 1), sizeof(uint64_t));
    uint64_t *B = (uint64_t *)calloc((size_t)(len + 1), sizeof(uint64_t));
    uint64_t *T = (uint64_t *)calloc((size_t)(len + 1), sizeof(uint64_t));
    C[0] = 1;
    B[0] = 1;
    int L = 0, m_shift = 1;
    uint64_t b_disc = 1;

    for (int idx = 0; idx < len; idx++) {
        uint64_t d = s[idx];
        for (int i = 1; i <= L; i++) { d = mod_add(d, mod_mul(C[i], s[idx - i], n), n); }
        if (st) st->fn_muls += (uint64_t)L;
        if (d == 0) {
            m_shift++;
        } else if (2 * L <= idx) {
            memcpy(T, C, (size_t)(L + 1) * sizeof(uint64_t));
            uint64_t coef = mod_mul(d, mod_inv(b_disc, n), n);
            if (st) st->fn_muls += 2;
            int newL = idx + 1 - L;
            for (int i = 0; i <= idx - m_shift + 1 && (i + m_shift) <= newL; i++) {
                if (B[i] != 0) {
                    uint64_t sub = mod_mul(coef, B[i], n);
                    C[i + m_shift] = mod_sub(C[i + m_shift], sub, n);
                    if (st) st->fn_muls++;
                }
            }
            memcpy(B, T, (size_t)(L + 1) * sizeof(uint64_t));
            L = newL;
            b_disc = d;
            m_shift = 1;
        } else {
            uint64_t coef = mod_mul(d, mod_inv(b_disc, n), n);
            if (st) st->fn_muls += 2;
            for (int i = 0; (i + m_shift) <= L; i++) {
                if (B[i] != 0) {
                    uint64_t sub = mod_mul(coef, B[i], n);
                    C[i + m_shift] = mod_sub(C[i + m_shift], sub, n);
                    if (st) st->fn_muls++;
                }
            }
            m_shift++;
        }
    }
    memcpy(C_out, C, (size_t)(L + 1) * sizeof(uint64_t));
    free(C);
    free(B);
    free(T);
    return L;
}

/* Solve overdetermined sparse inhomogeneous system M * z == rhs_u (mod n)
 * with num_rows >= num_cols (full column rank num_cols) via Symmetrized Sparse Wiedemann:
 * A = M^T * diag(D) * M (num_cols x num_cols), rhs_b = M^T * diag(D) * rhs_u.
 * Complexity: O(num_cols * nnz + num_cols^2) in F_n, O(num_cols + num_rows) RAM! */
static void spmv_mt_d_m(const SparseRow *rows, int num_rows, int num_cols, const uint64_t *D,
                        const uint64_t *vec_in, uint64_t *vec_out, uint64_t n, OpStats *st)
{
    memset(vec_out, 0, (size_t)num_cols * sizeof(uint64_t));
    for (int r = 0; r < num_rows; r++) {
        uint64_t dot = 0;
        for (int k = 0; k < rows[r].nnz; k++) {
            dot = mod_add(dot, mod_mul(rows[r].val[k], vec_in[rows[r].col[k]], n), n);
        }
        dot = mod_mul(dot, D[r], n);
        for (int k = 0; k < rows[r].nnz; k++) {
            int c = rows[r].col[k];
            vec_out[c] = mod_add(vec_out[c], mod_mul(rows[r].val[k], dot, n), n);
        }
        if (st) st->fn_muls += (uint64_t)(2 * rows[r].nnz + 1);
    }
}

static int wiedemann_solve_inhomogeneous(const SparseRow *rows, int num_rows, int num_cols,
                                         uint64_t n, uint64_t *z_out, uint64_t seed, OpStats *st)
{
    uint64_t *D = (uint64_t *)malloc((size_t)num_rows * sizeof(uint64_t));
    uint64_t *u_proj = (uint64_t *)malloc((size_t)num_cols * sizeof(uint64_t));
    uint64_t *b_vec = (uint64_t *)calloc((size_t)num_cols, sizeof(uint64_t));
    uint64_t *cur = (uint64_t *)malloc((size_t)num_cols * sizeof(uint64_t));
    uint64_t *nxt = (uint64_t *)malloc((size_t)num_cols * sizeof(uint64_t));
    int seq_len = 2 * num_cols + 4;
    uint64_t *seq = (uint64_t *)malloc((size_t)seq_len * sizeof(uint64_t));
    uint64_t *C = (uint64_t *)calloc((size_t)(seq_len + 1), sizeof(uint64_t));

    int solved = 0;
    for (int attempt = 0; attempt < 8 && !solved; attempt++) {
        for (int r = 0; r < num_rows; r++) { D[r] = (splitmix64(&seed) % (n - 1)) + 1; }
        for (int c = 0; c < num_cols; c++) {
            u_proj[c] = (splitmix64(&seed) % (n - 1)) + 1;
            b_vec[c] = 0;
        }
        for (int r = 0; r < num_rows; r++) {
            uint64_t du = mod_mul(D[r], rows[r].rhs_u, n);
            for (int k = 0; k < rows[r].nnz; k++) {
                int c = rows[r].col[k];
                b_vec[c] = mod_add(b_vec[c], mod_mul(rows[r].val[k], du, n), n);
            }
            if (st) st->fn_muls += (uint64_t)(rows[r].nnz + 1);
        }

        memcpy(cur, b_vec, (size_t)num_cols * sizeof(uint64_t));
        for (int t = 0; t < seq_len; t++) {
            uint64_t dot = 0;
            for (int c = 0; c < num_cols; c++) {
                dot = mod_add(dot, mod_mul(u_proj[c], cur[c], n), n);
            }
            if (st) st->fn_muls += (uint64_t)num_cols;
            seq[t] = dot;
            if (t + 1 < seq_len) {
                spmv_mt_d_m(rows, num_rows, num_cols, D, cur, nxt, n, st);
                uint64_t *tmp = cur;
                cur = nxt;
                nxt = tmp;
            }
        }

        int L = berlekamp_massey_fn(seq, seq_len, n, C, st);
        if (L <= 0 || C[L] == 0) continue;

        /* Horner evaluation: acc = sum_{j=0}^{L-1} C[j] * A^{L-1-j} b_vec */
        memcpy(cur, b_vec, (size_t)num_cols * sizeof(uint64_t));
        for (int j = 1; j < L; j++) {
            spmv_mt_d_m(rows, num_rows, num_cols, D, cur, nxt, n, st);
            for (int c = 0; c < num_cols; c++) {
                cur[c] = mod_add(nxt[c], mod_mul(C[j], b_vec[c], n), n);
            }
            if (st) st->fn_muls += (uint64_t)num_cols;
        }
        uint64_t neg_inv_cL = mod_neg(mod_inv(C[L], n), n);
        for (int c = 0; c < num_cols; c++) { z_out[c] = mod_mul(cur[c], neg_inv_cL, n); }
        if (st) st->fn_muls += (uint64_t)(num_cols + 1);

        /* Verify EVERY row M * z == rhs_u (mod n) */
        int all_ok = 1;
        for (int r = 0; r < num_rows; r++) {
            uint64_t lhs = 0;
            for (int k = 0; k < rows[r].nnz; k++) {
                lhs = mod_add(lhs, mod_mul(rows[r].val[k], z_out[rows[r].col[k]], n), n);
            }
            if (lhs != (rows[r].rhs_u % n)) {
                all_ok = 0;
                break;
            }
        }
        if (all_ok) solved = 1;
    }

    free(D);
    free(u_proj);
    free(b_vec);
    free(cur);
    free(nxt);
    free(seq);
    free(C);
    return solved;
}

/* Left-Nullspace Sparse Wiedemann for Cold Single-Target 2-LP IC:
 * Finds nonzero w in F_n^R such that w^T * M == 0 (mod n) and w . rhs_v != 0 (mod n),
 * then returns x_secret = -(w . rhs_u) * (w . rhs_v)^{-1} (mod n)!
 * Works even when M has arbitrary column rank deficiency! */
static void spmv_transpose_padded(const SparseRow *rows, int R, const uint64_t *in_v,
                                  uint64_t *out_v, uint64_t n, OpStats *st)
{
    /* Operator B = M^T (padded to R x R; columns >= num_cols_actual are 0, so out_v[c] = sum_r
     * M_{r,c} in_v[r]) */
    memset(out_v, 0, (size_t)R * sizeof(uint64_t));
    for (int r = 0; r < R; r++) {
        uint64_t vr = in_v[r];
        if (vr == 0) continue;
        for (int k = 0; k < rows[r].nnz; k++) {
            int c = rows[r].col[k];
            assert(c >= 0 && c < R);
            out_v[c] = mod_add(out_v[c], mod_mul(rows[r].val[k], vr, n), n);
        }
        if (st) st->fn_muls += (uint64_t)rows[r].nnz;
    }
}

static inline int __attribute__((unused)) wiedemann_left_kernel_dlp(const SparseRow *rows, int R,
                                                                    uint64_t n, uint64_t *x_out,
                                                                    uint64_t seed, OpStats *st)
{
    uint64_t *y = (uint64_t *)malloc((size_t)R * sizeof(uint64_t));
    uint64_t *u_proj = (uint64_t *)malloc((size_t)R * sizeof(uint64_t));
    uint64_t *cur = (uint64_t *)malloc((size_t)R * sizeof(uint64_t));
    uint64_t *nxt = (uint64_t *)malloc((size_t)R * sizeof(uint64_t));
    int seq_len = 2 * R + 4;
    uint64_t *seq = (uint64_t *)malloc((size_t)seq_len * sizeof(uint64_t));
    uint64_t *C = (uint64_t *)calloc((size_t)(seq_len + 1), sizeof(uint64_t));

    int ok = 0;
    for (int attempt = 0; attempt < 16 && !ok; attempt++) {
        for (int i = 0; i < R; i++) {
            y[i] = (splitmix64(&seed) % (n - 1)) + 1;
            u_proj[i] = (splitmix64(&seed) % (n - 1)) + 1;
        }
        /* y0 = B * y */
        spmv_transpose_padded(rows, R, y, cur, n, st);
        int is_zero = 1;
        for (int i = 0; i < R; i++)
            if (cur[i] != 0) {
                is_zero = 0;
                break;
            }

        uint64_t *w_cand = y;
        if (!is_zero) {
            for (int t = 0; t < seq_len; t++) {
                uint64_t dot = 0;
                for (int i = 0; i < R; i++) dot = mod_add(dot, mod_mul(u_proj[i], cur[i], n), n);
                if (st) st->fn_muls += (uint64_t)R;
                seq[t] = dot;
                if (t + 1 < seq_len) {
                    spmv_transpose_padded(rows, R, cur, nxt, n, st);
                    uint64_t *tmp = cur;
                    cur = nxt;
                    nxt = tmp;
                }
            }
            int L = berlekamp_massey_fn(seq, seq_len, n, C, st);
            if (L <= 0) continue;
            int k_last = L;
            while (k_last > 0 && C[k_last] == 0) k_last--;
            /* Evaluate Q_stripped(B) * y where Q_stripped(X) = X^{k_last} + C[1] X^{k_last-1} + ...
             * + C[k_last] */
            memcpy(cur, y, (size_t)R * sizeof(uint64_t));
            for (int j = 1; j <= k_last; j++) {
                spmv_transpose_padded(rows, R, cur, nxt, n, st);
                for (int i = 0; i < R; i++) { cur[i] = mod_add(nxt[i], mod_mul(C[j], y[i], n), n); }
                if (st) st->fn_muls += (uint64_t)R;
            }
            /* Step cur <- B * cur until B * cur == 0 (at most L - k_last + 1 steps) */
            int cur_nz = 0;
            for (int i = 0; i < R; i++)
                if (cur[i] != 0) {
                    cur_nz = 1;
                    break;
                }
            if (!cur_nz) continue;

            for (int step = 0; step <= (L - k_last + 2); step++) {
                spmv_transpose_padded(rows, R, cur, nxt, n, st);
                int nxt_nz = 0;
                for (int i = 0; i < R; i++)
                    if (nxt[i] != 0) {
                        nxt_nz = 1;
                        break;
                    }
                if (!nxt_nz) break;
                uint64_t *tmp = cur;
                cur = nxt;
                nxt = tmp;
            }
            w_cand = cur;
        }

        /* Verify B * w_cand == 0 and extract x = -(w . u) / (w . v) mod n */
        spmv_transpose_padded(rows, R, w_cand, nxt, n, st);
        int ker_ok = 1;
        for (int i = 0; i < R; i++)
            if (nxt[i] != 0) {
                ker_ok = 0;
                break;
            }
        if (!ker_ok) continue;

        uint64_t wu = 0, wv = 0;
        for (int r = 0; r < R; r++) {
            wu = mod_add(wu, mod_mul(w_cand[r], rows[r].rhs_u % n, n), n);
            wv = mod_add(wv, mod_mul(w_cand[r], rows[r].rhs_v % n, n), n);
        }
        if (wv != 0) {
            *x_out = mod_mul(mod_neg(wu, n), mod_inv(wv, n), n);
            ok = 1;
        }
    }

    free(y);
    free(u_proj);
    free(cur);
    free(nxt);
    free(seq);
    free(C);
    return ok;
}

#endif
