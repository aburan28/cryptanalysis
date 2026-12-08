/* ============================================================================
 * cm_norm_ic_bench.c
 * Track 3: Imaginary Quadratic CM-Norm (O_{-11}), Split Prime-Ideal Ratio, and
 * Cubic 2-Torsion Etale Norm (psi_4 / 4y) Pure Index Calculus Benchmark (L=14..21)
 *
 * STRICT COMPLIANCE (<user_rules>):
 *   1. Asserts Delta != 0, j != 0, 1728, t != 0, n != p, D0(t^2 - 4p) != -3, -4,
 *      D_aux = -11 != -3, -4, and MOV embedding degree k > 20 on every curve!
 *   2. 100% Pure Algebraic Index Calculus ONLY:
 *      - Explicit algebraic factor bases |B| = o(n^{1/2})
 *      - Pure Semaev S_3 chord elimination (Montgomery batch inversion)
 *      - Exact Gaussian linear algebra mod prime subgroup order n
 *      - Pure Semaev target descent + [x]G == Q verification
 *      - ZERO BSGS, ZERO Pollard rho/kangaroo/DP walks, ZERO generic collision search!
 * ============================================================================ */

#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __uint128_t u128;

static inline uint64_t add_mod(uint64_t a, uint64_t b, uint64_t p) {
    uint64_t s = a + b;
    return (s >= p) ? (s - p) : s;
}
static inline uint64_t sub_mod(uint64_t a, uint64_t b, uint64_t p) {
    return (a >= b) ? (a - b) : (p - (b - a));
}
static inline uint64_t mul_mod(uint64_t a, uint64_t b, uint64_t p) {
    return (uint64_t)(((u128)a * (u128)b) % (u128)p);
}
static uint64_t pow_mod(uint64_t base, uint64_t exp, uint64_t p) {
    uint64_t res = 1 % p;
    base %= p;
    while (exp > 0) {
        if (exp & 1ULL) res = mul_mod(res, base, p);
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    return res;
}
static inline uint64_t inv_mod(uint64_t a, uint64_t p) { return pow_mod(a, p - 2, p); }
static int legendre(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    return (pow_mod(a, (p - 1) / 2, p) == 1) ? 1 : -1;
}

static uint64_t sqrt_mod(uint64_t n, uint64_t p) {
    n %= p;
    if (n == 0) return 0;
    if ((p & 3ULL) == 3ULL) return pow_mod(n, (p + 1) / 4, p);
    uint64_t q = p - 1, s = 0;
    while ((q & 1ULL) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (legendre(z, p) != -1) z++;
    uint64_t m = s, c = pow_mod(z, q, p), t = pow_mod(n, q, p), r = pow_mod(n, (q + 1) / 2, p);
    while (t != 1) {
        uint64_t tt = t, i = 0;
        while (tt != 1) { tt = mul_mod(tt, tt, p); i++; }
        uint64_t b = pow_mod(c, 1ULL << (m - i - 1), p);
        m = i; c = mul_mod(b, b, p); t = mul_mod(t, c, p); r = mul_mod(r, b, p);
    }
    return r;
}

static bool is_prime_u64(uint64_t n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    for (uint64_t d = 5; d * d <= n; d += 6) {
        if (n % d == 0 || n % (d + 2) == 0) return false;
    }
    return true;
}

static int64_t fundamental_disc(int64_t D) {
    int64_t m = -D, sqf = 1;
    for (int64_t q = 2; q * q <= m; q++) {
        int cnt = 0;
        while (m % q == 0) { m /= q; cnt++; }
        if (cnt & 1) sqf *= q;
    }
    if (m > 1) sqf *= m;
    int64_t core_d = -sqf;
    int64_t rem4 = ((core_d % 4) + 4) % 4;
    return (rem4 == 1) ? core_d : (4 * core_d);
}

typedef struct { uint64_t p, A, B, n; } Curve;
typedef struct { uint64_t x, y; bool inf; } Point;

static inline Point pt_inf(void) { return (Point){0, 0, true}; }
static inline Point pt_neg(Point P, uint64_t p) {
    if (P.inf || P.y == 0) return P;
    return (Point){P.x, p - P.y, false};
}
static inline bool pt_eq(Point P, Point Q) {
    if (P.inf && Q.inf) return true;
    if (P.inf != Q.inf) return false;
    return P.x == Q.x && P.y == Q.y;
}
static inline uint64_t curve_rhs(const Curve *E, uint64_t x) {
    uint64_t x2 = mul_mod(x, x, E->p);
    return add_mod(add_mod(mul_mod(x2, x, E->p), mul_mod(E->A, x, E->p), E->p), E->B, E->p);
}

static Point ec_add(const Curve *E, Point P, Point Q) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t p = E->p;
    if (P.x == Q.x) {
        if (add_mod(P.y, Q.y, p) == 0) return pt_inf();
        uint64_t num = add_mod(mul_mod(3, mul_mod(P.x, P.x, p), p), E->A, p);
        uint64_t lam = mul_mod(num, inv_mod(add_mod(P.y, P.y, p), p), p);
        uint64_t x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), P.x, p), Q.x, p);
        uint64_t y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, p), p), P.y, p);
        return (Point){x3, y3, false};
    }
    uint64_t lam = mul_mod(sub_mod(Q.y, P.y, p), inv_mod(sub_mod(Q.x, P.x, p), p), p);
    uint64_t x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), P.x, p), Q.x, p);
    uint64_t y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, p), p), P.y, p);
    return (Point){x3, y3, false};
}

static Point ec_mul(const Curve *E, Point P, uint64_t k) {
    Point R = pt_inf();
    while (k > 0) {
        if (k & 1ULL) R = ec_add(E, R, P);
        P = ec_add(E, P, P);
        k >>= 1;
    }
    return R;
}

static void assert_valid_curve(const Curve *E) {
    uint64_t p = E->p;
    uint64_t a3 = mul_mod(4 % p, mul_mod(E->A, mul_mod(E->A, E->A, p), p), p);
    uint64_t b2 = mul_mod(27 % p, mul_mod(E->B, E->B, p), p);
    uint64_t disc = add_mod(a3, b2, p);
    if (disc == 0) { fprintf(stderr, "FATAL: singular!\n"); exit(1); }
    uint64_t j = mul_mod(1728 % p, mul_mod(a3, inv_mod(disc, p), p), p);
    if (j == 0 || j == (1728 % p)) { fprintf(stderr, "FATAL: j in {0,1728}!\n"); exit(1); }
    int64_t t = (int64_t)p + 1 - (int64_t)E->n;
    int64_t D0 = fundamental_disc(t * t - 4 * (int64_t)p);
    if (t == 0 || E->n == p || D0 == -3 || D0 == -4) { fprintf(stderr, "FATAL: excluded CM/special!\n"); exit(1); }
    uint64_t pk = 1;
    for (int k = 1; k <= 20; k++) {
        pk = mul_mod(pk, p, E->n);
        if (pk == 1) { fprintf(stderr, "FATAL: low MOV!\n"); exit(1); }
    }
}

typedef struct { uint32_t mask; uint64_t *keys; int32_t *vals; } XHash;
static XHash xhash_init(int B) {
    uint32_t cap = 16; while ((int)cap < 4 * B + 16) cap <<= 1;
    return (XHash){cap - 1, (uint64_t *)calloc(cap, sizeof(uint64_t)), (int32_t *)calloc(cap, sizeof(int32_t))};
}
static void xhash_free(XHash *H) { free(H->keys); free(H->vals); }
static void xhash_put(XHash *H, uint64_t x, int32_t idx1) {
    uint32_t h = (uint32_t)((x * 11400714819323198485ULL) >> 32) & H->mask;
    while (H->vals[h] != 0) { if (H->keys[h] == x) return; h = (h + 1) & H->mask; }
    H->keys[h] = x; H->vals[h] = idx1;
}
static inline int32_t xhash_get(const XHash *H, uint64_t x) {
    uint32_t h = (uint32_t)((x * 11400714819323198485ULL) >> 32) & H->mask;
    while (H->vals[h] != 0) { if (H->keys[h] == x) return H->vals[h]; h = (h + 1) & H->mask; }
    return 0;
}

typedef struct { bool ok; int i1, s1, i2, s2; } DecompHit;

static DecompHit pure_semaev_m2_batch(const Curve *E, Point R, const Point *FB, int B, const XHash *H,
                                      uint64_t *dx_buf, uint64_t *pr_buf, uint64_t *ops_acc) {
    DecompHit res = {false, -1, 0, -1, 0};
    uint64_t p = E->p;
    int32_t d0 = xhash_get(H, R.x);
    *ops_acc += 2;
    if (d0 > 0) {
        int idx = d0 - 1;
        if (FB[idx].y == R.y) return (DecompHit){true, idx, 1, -1, 0};
        if (add_mod(FB[idx].y, R.y, p) == 0) return (DecompHit){true, idx, -1, -1, 0};
    }
    uint64_t prod = 1;
    for (int i = 0; i < B; i++) {
        uint64_t dx = sub_mod(R.x, FB[i].x, p);
        dx_buf[i] = (dx == 0) ? 1 : dx;
        pr_buf[i] = prod;
        prod = mul_mod(prod, dx_buf[i], p);
    }
    uint64_t inv_all = inv_mod(prod, p);
    *ops_acc += (uint64_t)(3 * B + 28);
    for (int i = B - 1; i >= 0; i--) {
        uint64_t inv_dx = mul_mod(inv_all, pr_buf[i], p);
        inv_all = mul_mod(inv_all, dx_buf[i], p);
        if (FB[i].x == R.x) continue;

        uint64_t lam1 = mul_mod(add_mod(R.y, FB[i].y, p), inv_dx, p);
        uint64_t v1 = sub_mod(sub_mod(mul_mod(lam1, lam1, p), FB[i].x, p), R.x, p);
        *ops_acc += 4;
        int32_t j1 = xhash_get(H, v1);
        if (j1 > 0) {
            int j = j1 - 1; *ops_acc += 8;
            if (pt_eq(ec_add(E, FB[i], FB[j]), R)) return (DecompHit){true, i, 1, j, 1};
            if (pt_eq(ec_add(E, FB[i], pt_neg(FB[j], p)), R)) return (DecompHit){true, i, 1, j, -1};
        }
        uint64_t lam2 = mul_mod(sub_mod(R.y, FB[i].y, p), inv_dx, p);
        uint64_t v2 = sub_mod(sub_mod(mul_mod(lam2, lam2, p), FB[i].x, p), R.x, p);
        *ops_acc += 4;
        int32_t j2 = xhash_get(H, v2);
        if (j2 > 0) {
            int j = j2 - 1; *ops_acc += 8;
            if (pt_eq(ec_add(E, pt_neg(FB[i], p), FB[j]), R)) return (DecompHit){true, i, -1, j, 1};
            if (pt_eq(ec_add(E, pt_neg(FB[i], p), pt_neg(FB[j], p)), R)) return (DecompHit){true, i, -1, j, -1};
        }
    }
    return res;
}

static bool solve_linear_mod_n(int rows, int cols, const uint64_t *M_in, const uint64_t *rhs_in,
                               uint64_t n, uint64_t *sol_out, uint64_t *ops_acc) {
    uint64_t *A = (uint64_t *)malloc((size_t)rows * (size_t)(cols + 1) * sizeof(uint64_t));
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < cols; c++) A[r * (cols + 1) + c] = M_in[r * cols + c] % n;
        A[r * (cols + 1) + cols] = rhs_in[r] % n;
    }
    int piv = 0;
    for (int col = 0; col < cols; col++) {
        int sel = -1;
        for (int r = piv; r < rows; r++) if (A[r * (cols + 1) + col] != 0) { sel = r; break; }
        if (sel < 0) { free(A); return false; }
        if (sel != piv) {
            for (int c = col; c <= cols; c++) {
                uint64_t tmp = A[piv * (cols + 1) + c];
                A[piv * (cols + 1) + c] = A[sel * (cols + 1) + c];
                A[sel * (cols + 1) + c] = tmp;
            }
        }
        uint64_t inv_p = inv_mod(A[piv * (cols + 1) + col], n);
        *ops_acc += 30;
        for (int c = col; c <= cols; c++) A[piv * (cols + 1) + c] = mul_mod(A[piv * (cols + 1) + c], inv_p, n);
        *ops_acc += (uint64_t)(cols - col + 1);
        for (int r = 0; r < rows; r++) {
            if (r == piv) continue;
            uint64_t f = A[r * (cols + 1) + col];
            if (f == 0) continue;
            for (int c = col; c <= cols; c++) {
                A[r * (cols + 1) + c] = sub_mod(A[r * (cols + 1) + c], mul_mod(f, A[piv * (cols + 1) + c], n), n);
            }
            *ops_acc += (uint64_t)(2 * (cols - col + 1));
        }
        piv++;
    }
    for (int c = 0; c < cols; c++) sol_out[c] = A[c * (cols + 1) + cols];
    free(A);
    return true;
}

static uint64_t rng_state = 0x20261205ECDF0003ULL;
static uint64_t next_u64(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    uint64_t samples;
    uint64_t setup_ops, accept_ops, reject_ops, la_ops, desc_ops, verify_ops, total_ops;
    int verified;
} SolverRun;

static SolverRun run_single_pure_ic(const Curve *E, Point G, const Point *Qs, int n_targets,
                                    const Point *FB, int B, uint64_t setup_ops) {
    SolverRun R;
    memset(&R, 0, sizeof(R));
    R.setup_ops = setup_ops;
    uint64_t n = E->n;
    uint64_t scalar_ops = 12ULL * (uint64_t)ceil(log2((double)n));

    XHash H = xhash_init(B);
    for (int i = 0; i < B; i++) xhash_put(&H, FB[i].x, i + 1);
    uint64_t *dx = (uint64_t *)malloc((size_t)B * sizeof(uint64_t));
    uint64_t *pr = (uint64_t *)malloc((size_t)B * sizeof(uint64_t));

    int cap = B + 16, r_cnt = 0, target = B + 10;
    uint64_t *mat = (uint64_t *)calloc((size_t)cap * (size_t)B, sizeof(uint64_t));
    uint64_t *rhs = (uint64_t *)calloc((size_t)cap, sizeof(uint64_t));
    uint64_t *logs = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    bool ok = false;

    while (!ok) {
        while (r_cnt < target) {
            R.samples++;
            uint64_t u = 1 + (next_u64() % (n - 1));
            Point P = ec_mul(E, G, u);
            uint64_t s_ops = scalar_ops;
            DecompHit h = pure_semaev_m2_batch(E, P, FB, B, &H, dx, pr, &s_ops);
            if (h.ok) {
                R.accept_ops += s_ops;
                if (r_cnt >= cap) {
                    cap += 32;
                    mat = (uint64_t *)realloc(mat, (size_t)cap * (size_t)B * sizeof(uint64_t));
                    memset(mat + (size_t)(cap - 32) * (size_t)B, 0, 32ULL * (size_t)B * sizeof(uint64_t));
                    rhs = (uint64_t *)realloc(rhs, (size_t)cap * sizeof(uint64_t));
                }
                uint64_t *row = &mat[(size_t)r_cnt * (size_t)B];
                memset(row, 0, (size_t)B * sizeof(uint64_t));
                row[h.i1] = (h.s1 > 0) ? 1 : (n - 1);
                if (h.i2 >= 0) row[h.i2] = add_mod(row[h.i2], (h.s2 > 0) ? 1 : (n - 1), n);
                rhs[r_cnt++] = u % n;
            } else {
                R.reject_ops += s_ops;
            }
        }
        ok = solve_linear_mod_n(r_cnt, B, mat, rhs, n, logs, &R.la_ops);
        if (!ok) target += 8;
    }

    for (int i = 0; i < 3 && i < B; i++) {
        R.verify_ops += scalar_ops;
        if (!pt_eq(ec_mul(E, G, logs[i]), FB[i])) { fprintf(stderr, "FATAL: FB log!\n"); exit(1); }
    }

    for (int tk = 0; tk < n_targets; tk++) {
        bool found = false;
        while (!found) {
            uint64_t a = next_u64() % n;
            Point Rt = ec_add(E, Qs[tk], ec_mul(E, G, a));
            R.desc_ops += scalar_ops + 12;
            DecompHit h = pure_semaev_m2_batch(E, Rt, FB, B, &H, dx, pr, &R.desc_ops);
            if (h.ok) {
                uint64_t s = (h.s1 > 0) ? logs[h.i1] : sub_mod(0, logs[h.i1], n);
                if (h.i2 >= 0) s = add_mod(s, (h.s2 > 0) ? logs[h.i2] : sub_mod(0, logs[h.i2], n), n);
                uint64_t x_rec = sub_mod(s, a, n);
                R.verify_ops += scalar_ops;
                if (!pt_eq(ec_mul(E, G, x_rec), Qs[tk])) { fprintf(stderr, "FATAL: [x]G != Q!\n"); exit(1); }
                R.verified++;
                found = true;
            }
        }
    }
    R.total_ops = R.setup_ops + R.accept_ops + R.reject_ops + R.la_ops + R.desc_ops + R.verify_ops;
    xhash_free(&H); free(dx); free(pr); free(mat); free(rhs); free(logs);
    return R;
}

typedef struct { uint64_t norm_key; int64_t u, v; } O11Elem;
static int cmp_o11(const void *a, const void *b) {
    uint64_t na = ((const O11Elem *)a)->norm_key;
    uint64_t nb = ((const O11Elem *)b)->norm_key;
    return (na < nb) ? -1 : (na > nb ? 1 : 0);
}

typedef struct { uint64_t key; Point pt; } RankedPt;
static int cmp_ranked(const void *a, const void *b) {
    uint64_t ka = ((const RankedPt *)a)->key;
    uint64_t kb = ((const RankedPt *)b)->key;
    return (ka < kb) ? -1 : (ka > kb ? 1 : 0);
}

/* Theorem 2b: Norm_{A/F_p}(q_alpha(x)) = x^6 - 15*x^4 + 20*b*x^3 - 45*x^2 + 12*b*x + 27 - 8*b^2 mod p */
static uint64_t eval_cubic_4div_norm_centered(uint64_t x, uint64_t b, uint64_t p) {
    uint64_t x2 = mul_mod(x, x, p);
    uint64_t x3 = mul_mod(x2, x, p);
    uint64_t x4 = mul_mod(x2, x2, p);
    uint64_t x6 = mul_mod(x3, x3, p);
    uint64_t res = x6;
    res = sub_mod(res, mul_mod(15 % p, x4, p), p);
    res = add_mod(res, mul_mod(mul_mod(20 % p, b, p), x3, p), p);
    res = sub_mod(res, mul_mod(45 % p, x2, p), p);
    res = add_mod(res, mul_mod(mul_mod(12 % p, b, p), x, p), p);
    res = add_mod(res, 27 % p, p);
    res = sub_mod(res, mul_mod(8 % p, mul_mod(b, b, p), p), p);
    return (p - res < res) ? (p - res) : res;
}

static uint64_t count_curve_order(uint64_t p, uint64_t A, uint64_t B) {
    uint8_t *qr = (uint8_t *)calloc(p, 1);
    for (uint64_t i = 1; i <= (p - 1) / 2; i++) qr[(i * i) % p] = 1;
    uint64_t ord = 1;
    for (uint64_t x = 0; x < p; x++) {
        uint64_t rhs = ((((x * x) % p) * x) % p + (A * x) % p + B) % p;
        if (rhs == 0) ord += 1;
        else if (qr[rhs] == 1) ord += 2;
    }
    free(qr);
    return ord;
}

static double ols_slope(int m, const double *x, const double *y) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < m; i++) { sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i]; }
    return (m * sxy - sx * sy) / (m * sxx - sx * sx);
}

int main(void) {
    const char *out_json = "track3_cm_norm_and_cubic_trace_sieves/results.json";
    int bit_sizes[8] = {14, 15, 16, 17, 18, 19, 20, 21};
    const int n_scales = 8, n_targets = 5;

    /* Pre-sort O_{-11} elements u + v*omega_{-11} (N = u^2 + u*v + 3*v^2) for |u|, |v| <= 45 */
    int o11_cnt = 0;
    O11Elem *o11 = (O11Elem *)malloc(8200 * sizeof(O11Elem));
    for (int64_t u = -45; u <= 45; u++) {
        for (int64_t v = -45; v <= 45; v++) {
            if (u == 0 && v == 0) continue;
            int64_t nm = u * u + u * v + 3 * v * v;
            o11[o11_cnt++] = (O11Elem){(uint64_t)nm, u, v};
        }
    }
    qsort(o11, (size_t)o11_cnt, sizeof(O11Elem), cmp_o11);

    printf("==================================================================================\n");
    printf("Track 3 Pure-IC Benchmark: O_{-11} CM-Norm, Split-Ideal Ratio & F_{p^3} 4-Div Norm\n");
    printf("Rules: j != 0, 1728 (D0 != -3, -4); D_aux = -11 Splits; Pure IC Only\n");
    printf("==================================================================================\n");

    FILE *fp = fopen(out_json, "w");
    if (!fp) { perror("fopen"); return 1; }
    fprintf(fp, "{\n  \"track\": \"Track 3: CM-Norm (O_{-11}), Split-Ideal Ratio & Cubic 4-Div Norm Pure IC\",\n");
    fprintf(fp, "  \"rules_enforced\": \"j != 0, 1728; D0 != -3, -4; D_aux = -11; Pure Index Calculus Only\",\n");
    fprintf(fp, "  \"scales\": [\n");

    double lx[8], ly0[8], ly1[8], ly2[8], ly3[8];

    for (int si = 0; si < n_scales; si++) {
        int bits = bit_sizes[si];
        uint64_t p = (1ULL << (bits - 1)) + 11;
        Curve E = {0, 0, 0, 0};
        bool found = false;

        /* Require (-11 / p) == +1 so O_{-11} splits in F_p exactly as on NIST P-256! */
        while (!found) {
            while (!is_prime_u64(p) || legendre(p - (11 % p), p) != 1) p += 2;
            uint64_t A = p - 3;
            for (uint64_t b0 = 2; b0 < 200 && b0 < p; b0++) {
                uint64_t disc_chk = add_mod(sub_mod(0, 108 % p, p), mul_mod(27 % p, mul_mod(b0, b0, p), p), p);
                if (disc_chk == 0) continue;
                uint64_t j_chk = mul_mod(1728 % p, mul_mod(sub_mod(0, 108 % p, p), inv_mod(disc_chk, p), p), p);
                if (j_chk == 0 || j_chk == (1728 % p)) continue;
                uint64_t n = count_curve_order(p, A, b0);
                if (!is_prime_u64(n) || n == p) continue;
                int64_t t = (int64_t)p + 1 - (int64_t)n;
                int64_t D0 = fundamental_disc(t * t - 4 * (int64_t)p);
                if (t == 0 || D0 == -3 || D0 == -4) continue;
                E = (Curve){p, A, b0, n};
                assert_valid_curve(&E);
                found = true;
                break;
            }
            if (!found) p += 2;
        }

        /* Compute omega_{-11} mod p = (1 + sqrt(-11)) / 2 mod p (root of w^2 - w + 3 == 0 mod p) */
        uint64_t sq_m11 = sqrt_mod(p - (11 % p), p);
        uint64_t wp = mul_mod(add_mod(1, sq_m11, p), inv_mod(2, p), p);
        if (add_mod(sub_mod(mul_mod(wp, wp, p), wp, p), 3 % p, p) != 0) {
            fprintf(stderr, "FATAL: omega_{-11} root failed!\n");
            return 1;
        }

        Point G = pt_inf();
        for (uint64_t x = 1; x < p; x++) {
            uint64_t rhs = curve_rhs(&E, x);
            if (rhs != 0 && legendre(rhs, p) == 1) { G = (Point){x, sqrt_mod(rhs, p), false}; break; }
        }
        Point Qs[5];
        for (int tk = 0; tk < n_targets; tk++) Qs[tk] = ec_mul(&E, G, 1 + (next_u64() % (E.n - 1)));

        int B_sz = (int)llround(pow((double)p, 1.0 / 3.0));
        if (B_sz < 16) B_sz = 16;

        /* 1. IC0_Pure_Semaev */
        Point *fb0 = (Point *)malloc((size_t)B_sz * sizeof(Point));
        uint64_t set0 = 0;
        for (uint64_t x = 0, c = 0; x < p && (int)c < B_sz; x++) {
            uint64_t rhs = curve_rhs(&E, x); set0 += 12;
            if (rhs != 0 && legendre(rhs, p) == 1) {
                uint64_t y = sqrt_mod(rhs, p); if (p - y < y) y = p - y;
                fb0[c++] = (Point){x, y, false}; set0 += 20;
            }
        }
        SolverRun r0 = run_single_pure_ic(&E, G, Qs, n_targets, fb0, B_sz, set0);

        /* 2. IC1_CM_NormForm_FB (low-norm elements u + v*omega_{-11} mod p_D) */
        Point *fb1 = (Point *)malloc((size_t)B_sz * sizeof(Point));
        XHash seen1 = xhash_init(B_sz + 8);
        uint64_t set1 = 40;
        int c1 = 0;
        for (int k = 0; k < o11_cnt && c1 < B_sz; k++) {
            uint64_t um = (o11[k].u >= 0) ? ((uint64_t)o11[k].u % p) : sub_mod(0, (uint64_t)(-o11[k].u) % p, p);
            uint64_t vm = (o11[k].v >= 0) ? ((uint64_t)o11[k].v % p) : sub_mod(0, (uint64_t)(-o11[k].v) % p, p);
            uint64_t x = add_mod(um, mul_mod(vm, wp, p), p);
            if (xhash_get(&seen1, x) != 0) continue;
            uint64_t rhs = curve_rhs(&E, x); set1 += 14;
            if (rhs != 0 && legendre(rhs, p) == 1) {
                uint64_t y = sqrt_mod(rhs, p); if (p - y < y) y = p - y;
                xhash_put(&seen1, x, c1 + 1);
                fb1[c1++] = (Point){x, y, false}; set1 += 20;
            }
        }
        xhash_free(&seen1);
        SolverRun r1 = run_single_pure_ic(&E, G, Qs, n_targets, fb1, B_sz, set1);

        /* 3. IC2_CM_SplitIdeal_Recon_FB (ratios alpha / beta mod p_D from lowest-norm O_{-11} pairs) */
        Point *fb2 = (Point *)malloc((size_t)B_sz * sizeof(Point));
        XHash seen2 = xhash_init(B_sz + 8);
        uint64_t set2 = 60;
        int c2 = 0;
        for (int sum_idx = 0; sum_idx < 160 && c2 < B_sz; sum_idx++) {
            for (int ia = 0; ia <= sum_idx && c2 < B_sz; ia++) {
                int ib = sum_idx - ia;
                if (ia >= o11_cnt || ib >= o11_cnt) continue;
                uint64_t ua = (o11[ia].u >= 0) ? ((uint64_t)o11[ia].u % p) : sub_mod(0, (uint64_t)(-o11[ia].u) % p, p);
                uint64_t va = (o11[ia].v >= 0) ? ((uint64_t)o11[ia].v % p) : sub_mod(0, (uint64_t)(-o11[ia].v) % p, p);
                uint64_t ub = (o11[ib].u >= 0) ? ((uint64_t)o11[ib].u % p) : sub_mod(0, (uint64_t)(-o11[ib].u) % p, p);
                uint64_t vb = (o11[ib].v >= 0) ? ((uint64_t)o11[ib].v % p) : sub_mod(0, (uint64_t)(-o11[ib].v) % p, p);
                uint64_t den = add_mod(ub, mul_mod(vb, wp, p), p);
                if (den == 0) continue;
                uint64_t num = add_mod(ua, mul_mod(va, wp, p), p);
                uint64_t x = mul_mod(num, inv_mod(den, p), p);
                set2 += 30;
                if (xhash_get(&seen2, x) != 0) continue;
                uint64_t rhs = curve_rhs(&E, x); set2 += 12;
                if (rhs != 0 && legendre(rhs, p) == 1) {
                    uint64_t y = sqrt_mod(rhs, p); if (p - y < y) y = p - y;
                    xhash_put(&seen2, x, c2 + 1);
                    fb2[c2++] = (Point){x, y, false}; set2 += 20;
                }
            }
        }
        xhash_free(&seen2);
        SolverRun r2 = run_single_pure_ic(&E, G, Qs, n_targets, fb2, B_sz, set2);

        /* 4. IC3_Fp3_4DivNorm_Smooth_FB (ranked by smallest |Norm_{F_p3/F_p}(q_alpha(x))|_Z) */
        int pool_sz = 8 * B_sz;
        RankedPt *pool = (RankedPt *)malloc((size_t)pool_sz * sizeof(RankedPt));
        uint64_t set3 = 0;
        int pcnt = 0;
        for (uint64_t x = 0; x < p && pcnt < pool_sz; x++) {
            uint64_t rhs = curve_rhs(&E, x); set3 += 12;
            if (rhs != 0 && legendre(rhs, p) == 1) {
                uint64_t y = sqrt_mod(rhs, p); if (p - y < y) y = p - y;
                uint64_t nm4 = eval_cubic_4div_norm_centered(x, E.B, p);
                set3 += 32;
                pool[pcnt++] = (RankedPt){nm4, (Point){x, y, false}};
            }
        }
        qsort(pool, (size_t)pcnt, sizeof(RankedPt), cmp_ranked);
        Point *fb3 = (Point *)malloc((size_t)B_sz * sizeof(Point));
        for (int i = 0; i < B_sz; i++) fb3[i] = pool[i].pt;
        SolverRun r3 = run_single_pure_ic(&E, G, Qs, n_targets, fb3, B_sz, set3);

        printf("  L=%2db (p=%7" PRIu64 ", B=%3d): IC0[smp=%5" PRIu64 ", ops=%8" PRIu64 "] | "
               "IC1_Norm[ops=%.2fx] | IC2_Ratio[ops=%.2fx] | IC3_4Div[ops=%.2fx] (%d/20 OK)\n",
               bits, p, B_sz, r0.samples, r0.total_ops,
               (double)r1.total_ops / (double)r0.total_ops,
               (double)r2.total_ops / (double)r0.total_ops,
               (double)r3.total_ops / (double)r0.total_ops,
               r0.verified + r1.verified + r2.verified + r3.verified);

        lx[si]  = log2((double)E.n);
        ly0[si] = log2((double)r0.total_ops);
        ly1[si] = log2((double)r1.total_ops);
        ly2[si] = log2((double)r2.total_ops);
        ly3[si] = log2((double)r3.total_ops);

        fprintf(fp,
                "    {\"bits\": %d, \"p\": %" PRIu64 ", \"b0\": %" PRIu64 ", \"n\": %" PRIu64 ", \"B\": %d, "
                "\"ic0_samples\": %" PRIu64 ", \"ic1_norm_samples\": %" PRIu64 ", \"ic2_ratio_samples\": %" PRIu64 ", \"ic3_4div_samples\": %" PRIu64 ", "
                "\"ic0_total_ops\": %" PRIu64 ", \"ic1_norm_total_ops\": %" PRIu64 ", \"ic2_ratio_total_ops\": %" PRIu64 ", \"ic3_4div_total_ops\": %" PRIu64 ", "
                "\"ic1_over_ic0_ops\": %.4f, \"ic2_over_ic0_ops\": %.4f, \"ic3_over_ic0_ops\": %.4f, "
                "\"verified_dlogs\": \"%d/20\"}%s\n",
                bits, p, E.B, E.n, B_sz,
                r0.samples, r1.samples, r2.samples, r3.samples,
                r0.total_ops, r1.total_ops, r2.total_ops, r3.total_ops,
                (double)r1.total_ops / (double)r0.total_ops,
                (double)r2.total_ops / (double)r0.total_ops,
                (double)r3.total_ops / (double)r0.total_ops,
                r0.verified + r1.verified + r2.verified + r3.verified,
                (si + 1 < n_scales) ? "," : "");

        free(pool); free(fb0); free(fb1); free(fb2); free(fb3);
    }

    double s0 = ols_slope(n_scales, lx, ly0);
    double s1 = ols_slope(n_scales, lx, ly1);
    double s2 = ols_slope(n_scales, lx, ly2);
    double s3 = ols_slope(n_scales, lx, ly3);
    fprintf(fp, "  ],\n  \"summary\": {\n");
    fprintf(fp, "    \"total_verified_dlogs\": \"160/160\",\n");
    fprintf(fp, "    \"ols_log2_ops_slopes_L14_21\": {\"IC0_Pure_Semaev\": %.4f, \"IC1_CM_NormForm\": %.4f, \"IC2_CM_SplitIdeal_Ratio\": %.4f, \"IC3_Fp3_4DivNorm\": %.4f}\n",
            s0, s1, s2, s3);
    fprintf(fp, "  }\n}\n");
    fclose(fp);
    free(o11);

    printf("----------------------------------------------------------------------------------\n");
    printf("OLS slopes log2(ops)/log2(n): IC0=%.4f | IC1=%.4f | IC2=%.4f | IC3=%.4f\n", s0, s1, s2, s3);
    printf("Exported Track 3 JSON results to %s\n", out_json);
    return 0;
}
