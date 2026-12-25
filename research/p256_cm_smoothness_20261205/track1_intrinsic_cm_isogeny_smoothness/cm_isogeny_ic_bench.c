/* ============================================================================
 * cm_isogeny_ic_bench.c
 * Track 1: Intrinsic Frobenius CM Order Cl(O_K) Multi-Curve Isogeny & Twist-Elkies
 * Smoothness Pure Index Calculus Benchmark (L = 14 .. 21 bits, a = -3 NIST family)
 *
 * STRICT COMPLIANCE (<user_rules>):
 *   1. Asserts Delta != 0, j != 0, 1728, t != 0, n != p, D0(t^2 - 4p) != -3, -4,
 *      and MOV embedding degree k > 20 on every curve AND every isogenous codomain!
 *   2. 100% Pure Algebraic Index Calculus ONLY:
 *      - Explicit algebraic factor bases |B| = o(n^{1/2})
 *      - Pure Semaev S_3 chord elimination (batch Montgomery inversion) + Velu pushforwards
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
#include <time.h>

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
        if (exp & 1) res = mul_mod(res, base, p);
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    return res;
}
static inline uint64_t inv_mod(uint64_t a, uint64_t p) {
    return pow_mod(a, p - 2, p);
}
static int legendre(uint64_t a, uint64_t p) {
    a %= p;
    if (a == 0) return 0;
    uint64_t r = pow_mod(a, (p - 1) / 2, p);
    return (r == 1) ? 1 : -1;
}

/* Tonelli-Shanks modular square root */
static uint64_t sqrt_mod(uint64_t n, uint64_t p) {
    n %= p;
    if (n == 0) return 0;
    if ((p & 3ULL) == 3ULL) return pow_mod(n, (p + 1) / 4, p);
    uint64_t q = p - 1, s = 0;
    while ((q & 1ULL) == 0) { q >>= 1; s++; }
    uint64_t z = 2;
    while (legendre(z, p) != -1) z++;
    uint64_t m = s;
    uint64_t c = pow_mod(z, q, p);
    uint64_t t = pow_mod(n, q, p);
    uint64_t r = pow_mod(n, (q + 1) / 2, p);
    while (t != 1) {
        uint64_t tt = t, i = 0;
        while (tt != 1) { tt = mul_mod(tt, tt, p); i++; }
        uint64_t b = pow_mod(c, 1ULL << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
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

/* Fundamental discriminant D0 of negative integer D < 0 */
static int64_t fundamental_disc(int64_t D) {
    int64_t m = -D; /* > 0 */
    int64_t sqf = 1;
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

typedef struct {
    uint64_t p;
    uint64_t A;
    uint64_t B;
    uint64_t n;
} Curve;

typedef struct {
    uint64_t x;
    uint64_t y;
    bool inf;
} Point;

static inline Point pt_inf(void) {
    Point P = {0, 0, true};
    return P;
}
static inline Point pt_neg(Point P, uint64_t p) {
    if (P.inf || P.y == 0) return P;
    Point R = {P.x, p - P.y, false};
    return R;
}
static inline bool pt_eq(Point P, Point Q) {
    if (P.inf && Q.inf) return true;
    if (P.inf != Q.inf) return false;
    return P.x == Q.x && P.y == Q.y;
}
static inline uint64_t curve_rhs(const Curve *E, uint64_t x) {
    uint64_t x2 = mul_mod(x, x, E->p);
    uint64_t x3 = mul_mod(x2, x, E->p);
    return add_mod(add_mod(x3, mul_mod(E->A, x, E->p), E->p), E->B, E->p);
}
static inline bool pt_on_curve(const Curve *E, Point P) {
    if (P.inf) return true;
    return mul_mod(P.y, P.y, E->p) == curve_rhs(E, P.x);
}

static Point ec_add(const Curve *E, Point P, Point Q) {
    if (P.inf) return Q;
    if (Q.inf) return P;
    uint64_t p = E->p;
    if (P.x == Q.x) {
        if (add_mod(P.y, Q.y, p) == 0) return pt_inf();
        uint64_t num = add_mod(mul_mod(3, mul_mod(P.x, P.x, p), p), E->A, p);
        uint64_t den = inv_mod(add_mod(P.y, P.y, p), p);
        uint64_t lam = mul_mod(num, den, p);
        uint64_t x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), P.x, p), Q.x, p);
        uint64_t y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, p), p), P.y, p);
        Point R = {x3, y3, false};
        return R;
    }
    uint64_t num = sub_mod(Q.y, P.y, p);
    uint64_t den = inv_mod(sub_mod(Q.x, P.x, p), p);
    uint64_t lam = mul_mod(num, den, p);
    uint64_t x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), P.x, p), Q.x, p);
    uint64_t y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, p), p), P.y, p);
    Point R = {x3, y3, false};
    return R;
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

/* Assert mandatory <user_rules> non-special ordinary curve invariants */
static void assert_valid_curve(const Curve *E) {
    uint64_t p = E->p;
    uint64_t a3 = mul_mod(4 % p, mul_mod(E->A, mul_mod(E->A, E->A, p), p), p);
    uint64_t b2 = mul_mod(27 % p, mul_mod(E->B, E->B, p), p);
    uint64_t disc = add_mod(a3, b2, p);
    if (disc == 0) { fprintf(stderr, "FATAL: singular curve!\n"); exit(1); }
    uint64_t j = mul_mod(1728 % p, mul_mod(a3, inv_mod(disc, p), p), p);
    if (j == 0 || j == (1728 % p)) {
        fprintf(stderr, "FATAL: forbidden j in {0, 1728}!\n");
        exit(1);
    }
    int64_t t = (int64_t)p + 1 - (int64_t)E->n;
    if (t == 0 || E->n == p) {
        fprintf(stderr, "FATAL: supersingular or anomalous curve!\n");
        exit(1);
    }
    int64_t D_cm = t * t - 4 * (int64_t)p;
    int64_t D0 = fundamental_disc(D_cm);
    if (D0 == -3 || D0 == -4) {
        fprintf(stderr, "FATAL: forbidden CM fundamental discriminant D0 in {-3, -4}!\n");
        exit(1);
    }
    uint64_t pk = 1;
    for (int k = 1; k <= 20; k++) {
        pk = mul_mod(pk, p, E->n);
        if (pk == 1) { fprintf(stderr, "FATAL: low MOV embedding degree!\n"); exit(1); }
    }
}

/* Vélu isogeny of odd prime degree ell (here ell in {3, 5}) with rational kernel abscissae */
typedef struct {
    int half_deg;          /* (ell - 1) / 2 */
    uint64_t xk[4];        /* kernel abscissae in F_p */
    uint64_t tk[4];        /* 3*xk^2 + A */
    uint64_t uk[4];        /* 2*(xk^3 + A*xk + B) */
    Curve codomain;
} VeluIsogeny;

static VeluIsogeny build_velu_from_abscissae(const Curve *E, int half_deg, const uint64_t *xs) {
    VeluIsogeny V;
    memset(&V, 0, sizeof(V));
    uint64_t p = E->p;
    V.half_deg = half_deg;
    uint64_t sum_t = 0, sum_w = 0;
    for (int i = 0; i < half_deg; i++) {
        uint64_t x = xs[i];
        V.xk[i] = x;
        /* Vélu (1971) for odd order > 2 ({+Q, -Q} pair): v_Q = 2*(3*x^2 + A), u_Q = 4*(x^3 + A*x + B) */
        uint64_t tk = mul_mod(2, add_mod(mul_mod(3, mul_mod(x, x, p), p), E->A, p), p);
        uint64_t uk = mul_mod(4, curve_rhs(E, x), p);
        uint64_t wk = add_mod(uk, mul_mod(x, tk, p), p);
        V.tk[i] = tk;
        V.uk[i] = uk;
        sum_t = add_mod(sum_t, tk, p);
        sum_w = add_mod(sum_w, wk, p);
    }
    V.codomain.p = p;
    V.codomain.A = sub_mod(E->A, mul_mod(5, sum_t, p), p);
    V.codomain.B = sub_mod(E->B, mul_mod(7, sum_w, p), p);
    V.codomain.n = E->n;
    assert_valid_curve(&V.codomain);
    return V;
}

static Point eval_velu(const VeluIsogeny *V, Point P, uint64_t *ops_acc) {
    if (P.inf) return pt_inf();
    uint64_t p = V->codomain.p;
    uint64_t X = P.x;
    uint64_t y_fac = 1;
    for (int i = 0; i < V->half_deg; i++) {
        uint64_t dx = sub_mod(P.x, V->xk[i], p);
        uint64_t inv_dx = inv_mod(dx, p);
        uint64_t inv_dx2 = mul_mod(inv_dx, inv_dx, p);
        uint64_t inv_dx3 = mul_mod(inv_dx2, inv_dx, p);
        uint64_t dx_term = add_mod(mul_mod(V->tk[i], inv_dx, p), mul_mod(V->uk[i], inv_dx2, p), p);
        X = add_mod(X, dx_term, p);
        uint64_t dy_term = add_mod(mul_mod(V->tk[i], inv_dx2, p), mul_mod(mul_mod(2, V->uk[i], p), inv_dx3, p), p);
        y_fac = sub_mod(y_fac, dy_term, p);
        *ops_acc += 14;
    }
    uint64_t Y = mul_mod(P.y, y_fac, p);
    *ops_acc += 1;
    Point Q = {X, Y, false};
    return Q;
}

/* Quadratic twist curve: d * y^2 = x^3 + A*x + B  <=>  Y^2 = X^3 + (A*d^2)*X + (B*d^3) with X = d*x */
static void find_twist_3_5_abscissae(const Curve *E, uint64_t *x3_out, uint64_t *x5_out) {
    uint64_t p = E->p;
    uint64_t nt = 2 * p + 2 - E->n; /* #E^t(F_p) = p + 1 + t */
    uint64_t d = 2;
    while (legendre(d, p) != -1) d++;
    uint64_t d2 = mul_mod(d, d, p);
    uint64_t d3 = mul_mod(d2, d, p);
    uint64_t inv_d = inv_mod(d, p);
    Curve Et = {p, mul_mod(E->A, d2, p), mul_mod(E->B, d3, p), nt};

    uint64_t m3 = nt; while (m3 % 3ULL == 0) m3 /= 3ULL;
    uint64_t m5 = nt; while (m5 % 5ULL == 0) m5 /= 5ULL;
    bool got3 = false, got5 = false;
    for (uint64_t X = 1; X < p && (!got3 || !got5); X++) {
        uint64_t rhs = curve_rhs(&Et, X);
        if (legendre(rhs, p) == 1) {
            Point Pt = {X, sqrt_mod(rhs, p), false};
            if (!got3) {
                Point T3 = ec_mul(&Et, Pt, m3);
                if (!T3.inf) {
                    while (!ec_mul(&Et, T3, 3).inf) T3 = ec_mul(&Et, T3, 3);
                    x3_out[0] = mul_mod(T3.x, inv_d, p);
                    got3 = true;
                }
            }
            if (!got5) {
                Point T5 = ec_mul(&Et, Pt, m5);
                if (!T5.inf) {
                    while (!ec_mul(&Et, T5, 5).inf) T5 = ec_mul(&Et, T5, 5);
                    Point T5_2 = ec_add(&Et, T5, T5);
                    x5_out[0] = mul_mod(T5.x, inv_d, p);
                    x5_out[1] = mul_mod(T5_2.x, inv_d, p);
                    got5 = true;
                }
            }
        }
    }
    if (!got3 || !got5) {
        fprintf(stderr, "FATAL: failed to locate twist 3/5 torsion!\n");
        exit(1);
    }
}

/* Open-addressed hash table mapping F_p abscissa -> 1-based FB index */
typedef struct {
    uint32_t mask;
    uint64_t *keys;
    int32_t *vals;
} XHash;

static XHash xhash_init(int B) {
    uint32_t cap = 16;
    while ((int)cap < 4 * B + 16) cap <<= 1;
    XHash H;
    H.mask = cap - 1;
    H.keys = (uint64_t *)calloc(cap, sizeof(uint64_t));
    H.vals = (int32_t *)calloc(cap, sizeof(int32_t));
    return H;
}
static void xhash_free(XHash *H) {
    free(H->keys);
    free(H->vals);
}
static void xhash_put(XHash *H, uint64_t x, int32_t idx1) {
    uint32_t h = (uint32_t)((x * 11400714819323198485ULL) >> 32) & H->mask;
    while (H->vals[h] != 0) {
        if (H->keys[h] == x) return;
        h = (h + 1) & H->mask;
    }
    H->keys[h] = x;
    H->vals[h] = idx1;
}
static inline int32_t xhash_get(const XHash *H, uint64_t x) {
    uint32_t h = (uint32_t)((x * 11400714819323198485ULL) >> 32) & H->mask;
    while (H->vals[h] != 0) {
        if (H->keys[h] == x) return H->vals[h];
        h = (h + 1) & H->mask;
    }
    return 0;
}

/* Pure algebraic m=2 Semaev chord decomposition over FB[0..B-1] using batch Montgomery inversion */
typedef struct {
    bool ok;
    int i1, s1;
    int i2, s2;
} DecompHit;

static DecompHit pure_semaev_m2_batch(const Curve *E, Point R, const Point *FB, int B, const XHash *H,
                                      uint64_t *scratch_dx, uint64_t *scratch_pref, uint64_t *ops_acc) {
    DecompHit res = {false, -1, 0, -1, 0};
    uint64_t p = E->p;

    int32_t direct = xhash_get(H, R.x);
    *ops_acc += 2;
    if (direct > 0) {
        int idx = direct - 1;
        if (FB[idx].y == R.y) { res.ok = true; res.i1 = idx; res.s1 = 1; return res; }
        if (add_mod(FB[idx].y, R.y, p) == 0) { res.ok = true; res.i1 = idx; res.s1 = -1; return res; }
    }

    /* Batch invert (R.x - FB[i].x) mod p across i = 0..B-1: 3*(B-1) M + 1 Inv */
    uint64_t prod = 1;
    for (int i = 0; i < B; i++) {
        uint64_t dx = sub_mod(R.x, FB[i].x, p);
        scratch_dx[i] = (dx == 0) ? 1 : dx;
        scratch_pref[i] = prod;
        prod = mul_mod(prod, scratch_dx[i], p);
    }
    uint64_t inv_all = inv_mod(prod, p);
    *ops_acc += (uint64_t)(3 * B + 28);

    for (int i = B - 1; i >= 0; i--) {
        uint64_t inv_dx = mul_mod(inv_all, scratch_pref[i], p);
        inv_all = mul_mod(inv_all, scratch_dx[i], p);
        if (FB[i].x == R.x) continue;

        /* Branch 1: R = FB[i] + (+/- FB[j]) => chord through R and -FB[i] */
        uint64_t lam1 = mul_mod(add_mod(R.y, FB[i].y, p), inv_dx, p);
        uint64_t v1 = sub_mod(sub_mod(mul_mod(lam1, lam1, p), FB[i].x, p), R.x, p);
        *ops_acc += 4;
        int32_t j1 = xhash_get(H, v1);
        if (j1 > 0) {
            int j = j1 - 1;
            *ops_acc += 8;
            if (pt_eq(ec_add(E, FB[i], FB[j]), R)) {
                res.ok = true; res.i1 = i; res.s1 = 1; res.i2 = j; res.s2 = 1; return res;
            }
            if (pt_eq(ec_add(E, FB[i], pt_neg(FB[j], p)), R)) {
                res.ok = true; res.i1 = i; res.s1 = 1; res.i2 = j; res.s2 = -1; return res;
            }
        }

        /* Branch 2: R = -FB[i] + (+/- FB[j]) => chord through R and +FB[i] */
        uint64_t lam2 = mul_mod(sub_mod(R.y, FB[i].y, p), inv_dx, p);
        uint64_t v2 = sub_mod(sub_mod(mul_mod(lam2, lam2, p), FB[i].x, p), R.x, p);
        *ops_acc += 4;
        int32_t j2 = xhash_get(H, v2);
        if (j2 > 0) {
            int j = j2 - 1;
            *ops_acc += 8;
            if (pt_eq(ec_add(E, pt_neg(FB[i], p), FB[j]), R)) {
                res.ok = true; res.i1 = i; res.s1 = -1; res.i2 = j; res.s2 = 1; return res;
            }
            if (pt_eq(ec_add(E, pt_neg(FB[i], p), pt_neg(FB[j], p)), R)) {
                res.ok = true; res.i1 = i; res.s1 = -1; res.i2 = j; res.s2 = -1; return res;
            }
        }
    }
    return res;
}

/* Exact Gaussian elimination over Z/nZ for R rows x V cols (R >= V). Returns true iff full rank V. */
static bool solve_linear_mod_n(int rows, int cols, const uint64_t *M_in, const uint64_t *rhs_in,
                               uint64_t n, uint64_t *sol_out, uint64_t *ops_acc) {
    uint64_t *A = (uint64_t *)malloc((size_t)rows * (size_t)(cols + 1) * sizeof(uint64_t));
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < cols; c++) A[r * (cols + 1) + c] = M_in[r * cols + c] % n;
        A[r * (cols + 1) + cols] = rhs_in[r] % n;
    }
    int piv_row = 0;
    for (int col = 0; col < cols; col++) {
        int sel = -1;
        for (int r = piv_row; r < rows; r++) {
            if (A[r * (cols + 1) + col] != 0) { sel = r; break; }
        }
        if (sel < 0) { free(A); return false; }
        if (sel != piv_row) {
            for (int c = col; c <= cols; c++) {
                uint64_t tmp = A[piv_row * (cols + 1) + c];
                A[piv_row * (cols + 1) + c] = A[sel * (cols + 1) + c];
                A[sel * (cols + 1) + c] = tmp;
            }
        }
        uint64_t inv_p = inv_mod(A[piv_row * (cols + 1) + col], n);
        *ops_acc += 30;
        for (int c = col; c <= cols; c++) {
            A[piv_row * (cols + 1) + c] = mul_mod(A[piv_row * (cols + 1) + c], inv_p, n);
        }
        *ops_acc += (uint64_t)(cols - col + 1);
        for (int r = 0; r < rows; r++) {
            if (r == piv_row) continue;
            uint64_t factor = A[r * (cols + 1) + col];
            if (factor == 0) continue;
            for (int c = col; c <= cols; c++) {
                uint64_t sub = mul_mod(factor, A[piv_row * (cols + 1) + c], n);
                A[r * (cols + 1) + c] = sub_mod(A[r * (cols + 1) + c], sub, n);
            }
            *ops_acc += (uint64_t)(2 * (cols - col + 1));
        }
        piv_row++;
    }
    for (int c = 0; c < cols; c++) sol_out[c] = A[c * (cols + 1) + cols];
    free(A);
    return true;
}

/* SplitMix64 deterministic PRNG */
static uint64_t rng_state = 0x20261205ECDF0001ULL;
static uint64_t next_u64(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    int total_vars;
    int rels_collected;
    uint64_t rel_samples;
    double avg_desc_trials;
    uint64_t fb_setup_ops;
    uint64_t decomp_accept_ops;
    uint64_t decomp_reject_ops;
    uint64_t linalg_ops;
    uint64_t descent_ops;
    uint64_t verify_ops;
    uint64_t total_ops;
    int verified_targets;
} BenchMetrics;

/* Generic W-curve pure-IC engine (W=1 covers single-curve IC0 & IC3; W=4 covers Cl(O_K) multi-curve IC1 & IC2!) */
static BenchMetrics run_multicurve_pure_ic(
    int W,
    const Curve *curves,         /* curves[0..W-1], curves[0] is base curve E0 */
    const VeluIsogeny *phi_from0,/* phi_from0[1..W-1]: explicit F_p-isogeny E0 -> E_w (Wait: E_3 uses E0->E1->E3!) */
    bool chain_w3_via_w1,
    Point G0,
    const Point *Q_targets,
    int n_targets,
    Point **FB_per_curve,
    const int *B_per_curve,
    uint64_t fb_setup_ops)
{
    BenchMetrics M;
    memset(&M, 0, sizeof(M));
    M.fb_setup_ops = fb_setup_ops;
    uint64_t n = curves[0].n;
    uint64_t scalar_ops = 12ULL * (uint64_t)ceil(log2((double)n));

    int offsets[8] = {0};
    int V_tot = 0, max_Bw = 0;
    XHash hashes[8];
    for (int w = 0; w < W; w++) {
        offsets[w] = V_tot;
        V_tot += B_per_curve[w];
        if (B_per_curve[w] > max_Bw) max_Bw = B_per_curve[w];
        hashes[w] = xhash_init(B_per_curve[w]);
        for (int i = 0; i < B_per_curve[w]; i++) {
            xhash_put(&hashes[w], FB_per_curve[w][i].x, i + 1);
        }
    }
    M.total_vars = V_tot;

    uint64_t *scratch_dx = (uint64_t *)malloc((size_t)max_Bw * sizeof(uint64_t));
    uint64_t *scratch_pr = (uint64_t *)malloc((size_t)max_Bw * sizeof(uint64_t));

    int cap_rows = V_tot + 16;
    uint64_t *mat = (uint64_t *)calloc((size_t)cap_rows * (size_t)V_tot, sizeof(uint64_t));
    uint64_t *rhs = (uint64_t *)calloc((size_t)cap_rows, sizeof(uint64_t));
    uint64_t *fb_logs = (uint64_t *)calloc((size_t)V_tot, sizeof(uint64_t));

    int r_cnt = 0;
    int target_rows = V_tot + 10;
    bool solved = false;

    while (!solved) {
        while (r_cnt < target_rows) {
            M.rel_samples++;
            uint64_t u = 1 + (next_u64() % (n - 1));
            Point R0 = ec_mul(&curves[0], G0, u);
            uint64_t sample_ops = scalar_ops;

            Point Rw[4];
            Rw[0] = R0;
            if (W > 1) {
                Rw[1] = eval_velu(&phi_from0[1], R0, &sample_ops);
                Rw[2] = eval_velu(&phi_from0[2], R0, &sample_ops);
                if (W > 3) {
                    Rw[3] = chain_w3_via_w1 ? eval_velu(&phi_from0[3], Rw[1], &sample_ops)
                                            : eval_velu(&phi_from0[3], R0, &sample_ops);
                }
            }

            bool any_hit = false;
            for (int w = 0; w < W; w++) {
                DecompHit h = pure_semaev_m2_batch(&curves[w], Rw[w], FB_per_curve[w], B_per_curve[w],
                                                   &hashes[w], scratch_dx, scratch_pr, &sample_ops);
                if (h.ok) {
                    any_hit = true;
                    if (r_cnt >= cap_rows) {
                        cap_rows += 32;
                        mat = (uint64_t *)realloc(mat, (size_t)cap_rows * (size_t)V_tot * sizeof(uint64_t));
                        memset(mat + (size_t)(cap_rows - 32) * (size_t)V_tot, 0, 32ULL * (size_t)V_tot * sizeof(uint64_t));
                        rhs = (uint64_t *)realloc(rhs, (size_t)cap_rows * sizeof(uint64_t));
                    }
                    uint64_t *row = &mat[(size_t)r_cnt * (size_t)V_tot];
                    memset(row, 0, (size_t)V_tot * sizeof(uint64_t));
                    int c1 = offsets[w] + h.i1;
                    row[c1] = (h.s1 > 0) ? 1 : (n - 1);
                    if (h.i2 >= 0) {
                        int c2 = offsets[w] + h.i2;
                        uint64_t delta2 = (h.s2 > 0) ? 1 : (n - 1);
                        row[c2] = add_mod(row[c2], delta2, n);
                    }
                    rhs[r_cnt] = u % n;
                    r_cnt++;
                    if (r_cnt >= target_rows) break;
                }
            }
            if (any_hit) M.decomp_accept_ops += sample_ops;
            else M.decomp_reject_ops += sample_ops;
        }

        solved = solve_linear_mod_n(r_cnt, V_tot, mat, rhs, n, fb_logs, &M.linalg_ops);
        if (!solved) target_rows += 8;
    }
    M.rels_collected = r_cnt;

    /* Verify FB discrete logs on each curve w relative to G_w = phi_w(G0)! */
    Point Gw[4];
    Gw[0] = G0;
    uint64_t dummy_ops = 0;
    if (W > 1) {
        Gw[1] = eval_velu(&phi_from0[1], G0, &dummy_ops);
        Gw[2] = eval_velu(&phi_from0[2], G0, &dummy_ops);
        if (W > 3) Gw[3] = eval_velu(&phi_from0[3], Gw[1], &dummy_ops);
    }
    for (int w = 0; w < W; w++) {
        int check_cnt = (B_per_curve[w] < 2) ? B_per_curve[w] : 2;
        for (int i = 0; i < check_cnt; i++) {
            uint64_t lg = fb_logs[offsets[w] + i];
            M.verify_ops += scalar_ops;
            if (!pt_eq(ec_mul(&curves[w], Gw[w], lg), FB_per_curve[w][i])) {
                fprintf(stderr, "FATAL: FB discrete log mismatch on curve w=%d, i=%d!\n", w, i);
                exit(1);
            }
        }
    }

    /* Pure Semaev Target Descent on each Q_k in Q_targets */
    uint64_t desc_trials_sum = 0;
    for (int tk = 0; tk < n_targets; tk++) {
        Point Qk = Q_targets[tk];
        bool desc_ok = false;
        while (!desc_ok) {
            desc_trials_sum++;
            uint64_t a_off = next_u64() % n;
            Point R0 = ec_add(&curves[0], Qk, ec_mul(&curves[0], G0, a_off));
            M.descent_ops += scalar_ops + 12;

            Point Rw[4];
            Rw[0] = R0;
            if (W > 1) {
                Rw[1] = eval_velu(&phi_from0[1], R0, &M.descent_ops);
                Rw[2] = eval_velu(&phi_from0[2], R0, &M.descent_ops);
                if (W > 3) Rw[3] = eval_velu(&phi_from0[3], Rw[1], &M.descent_ops);
            }
            for (int w = 0; w < W; w++) {
                DecompHit h = pure_semaev_m2_batch(&curves[w], Rw[w], FB_per_curve[w], B_per_curve[w],
                                                   &hashes[w], scratch_dx, scratch_pr, &M.descent_ops);
                if (h.ok) {
                    uint64_t l1 = fb_logs[offsets[w] + h.i1];
                    uint64_t sum_log = (h.s1 > 0) ? l1 : sub_mod(0, l1, n);
                    if (h.i2 >= 0) {
                        uint64_t l2 = fb_logs[offsets[w] + h.i2];
                        uint64_t term2 = (h.s2 > 0) ? l2 : sub_mod(0, l2, n);
                        sum_log = add_mod(sum_log, term2, n);
                    }
                    uint64_t x_rec = sub_mod(sum_log, a_off, n);
                    M.verify_ops += scalar_ops;
                    if (!pt_eq(ec_mul(&curves[0], G0, x_rec), Qk)) {
                        fprintf(stderr, "FATAL: [x]G == Q verification failed!\n");
                        exit(1);
                    }
                    M.verified_targets++;
                    desc_ok = true;
                    break;
                }
            }
        }
    }
    M.avg_desc_trials = (double)desc_trials_sum / (double)n_targets;
    M.total_ops = M.fb_setup_ops + M.decomp_accept_ops + M.decomp_reject_ops +
                  M.linalg_ops + M.descent_ops + M.verify_ops;

    for (int w = 0; w < W; w++) xhash_free(&hashes[w]);
    free(scratch_dx);
    free(scratch_pr);
    free(mat);
    free(rhs);
    free(fb_logs);
    return M;
}

static void build_interval_fb(const Curve *E, int B_target, Point *out_pts, uint64_t *setup_ops) {
    uint64_t p = E->p;
    int cnt = 0;
    for (uint64_t x = 0; x < p && cnt < B_target; x++) {
        uint64_t rhs = curve_rhs(E, x);
        *setup_ops += 12;
        if (rhs != 0 && legendre(rhs, p) == 1) {
            uint64_t y = sqrt_mod(rhs, p);
            if (p - y < y) y = p - y;
            out_pts[cnt++] = (Point){x, y, false};
            *setup_ops += 20;
        }
    }
}

/* Couveignes-Lercier / Twist-Elkies Period-Seeded FB:
 * Centers candidate abscissae around rational twist-torsion abscissae {x3, x5_0, x5_1}
 * and their algebraic multiples (x_k + delta mod p), lifting valid QR abscissae to E0(F_p)! */
static void build_twist_period_fb(const Curve *E, uint64_t x3, const uint64_t *x5,
                                  int B_target, Point *out_pts, uint64_t *setup_ops) {
    uint64_t p = E->p;
    uint64_t seeds[3] = {x3, x5[0], x5[1]};
    XHash seen = xhash_init(B_target + 8);
    int cnt = 0;
    for (uint64_t delta = 1; delta < p && cnt < B_target; delta++) {
        for (int s = 0; s < 3 && cnt < B_target; s++) {
            uint64_t x = add_mod(seeds[s], delta, p);
            if (xhash_get(&seen, x) != 0) continue;
            uint64_t rhs = curve_rhs(E, x);
            *setup_ops += 14;
            if (rhs != 0 && legendre(rhs, p) == 1) {
                uint64_t y = sqrt_mod(rhs, p);
                if (p - y < y) y = p - y;
                xhash_put(&seen, x, cnt + 1);
                out_pts[cnt++] = (Point){x, y, false};
                *setup_ops += 20;
            }
        }
    }
    xhash_free(&seen);
}

/* Count #E(F_p) on small prime p <= 2^21 via Legendre symbol table/sum */
static uint64_t count_curve_order(uint64_t p, uint64_t A, uint64_t B) {
    uint8_t *qr = (uint8_t *)calloc(p, 1); /* 0:0, 1:QR, 2:NQR */
    for (uint64_t i = 1; i <= (p - 1) / 2; i++) {
        qr[(i * i) % p] = 1;
    }
    uint64_t ord = 1; /* point at infinity */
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
    for (int i = 0; i < m; i++) {
        sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i];
    }
    return (m * sxy - sx * sy) / (m * sxx - sx * sx);
}

int main(void) {
    const char *out_json = "track1_intrinsic_cm_isogeny_smoothness/results.json";
    int bit_sizes[8] = {14, 15, 16, 17, 18, 19, 20, 21};
    const int n_scales = 8;
    const int n_targets = 5;

    printf("==================================================================================\n");
    printf("Track 1 Pure-IC Benchmark: Cl(O_K) Multi-Curve Velu Isogeny & Twist-Period Bases\n");
    printf("Rules: j != 0, 1728 (D0 != -3, -4); 15 | #E^t(F_p) (NIST P-256 Twist Family)\n");
    printf("==================================================================================\n");

    FILE *fp = fopen(out_json, "w");
    if (!fp) { perror("fopen"); return 1; }
    fprintf(fp, "{\n  \"track\": \"Track 1: Intrinsic Frobenius CM Order Cl(O_K) Isogeny & Twist-Period Pure IC\",\n");
    fprintf(fp, "  \"rules_enforced\": \"j != 0, 1728; D0 != -3, -4; Pure Index Calculus Only (Zero BSGS / Zero Rho)\",\n");
    fprintf(fp, "  \"scales\": [\n");

    double log2_n[8], log2_ic0[8], log2_ic1[8], log2_ic2[8], log2_ic3[8];
    double s_ic0[8], s_ic1[8], s_ic2[8];

    for (int si = 0; si < n_scales; si++) {
        int bits = bit_sizes[si];
        uint64_t p = (1ULL << (bits - 1)) + 15;
        Curve E0 = {0, 0, 0, 0};
        bool found = false;

        /* Find NIST-like curve: p == 1 (mod 15) optional, y^2 = x^3 - 3x + b0,
         * prime order n = #E0(F_p), 15 | #E0^t(F_p) = 2p + 2 - n, j != 0,1728, D0 != -3,-4 */
        while (!found) {
            while (!is_prime_u64(p)) p += 2;
            uint64_t A = p - 3;
            for (uint64_t b0 = 2; b0 < 300 && b0 < p; b0++) {
                uint64_t disc_chk = (4ULL * 24ULL + 27ULL * ((b0 * b0) % p)) % p;
                /* Wait: 4*(-3)^3 + 27*b0^2 = -108 + 27*b0^2 */
                disc_chk = add_mod(sub_mod(0, 108 % p, p), mul_mod(27 % p, mul_mod(b0, b0, p), p), p);
                if (disc_chk == 0) continue;
                uint64_t j_chk = mul_mod(1728 % p, mul_mod(sub_mod(0, 108 % p, p), inv_mod(disc_chk, p), p), p);
                if (j_chk == 0 || j_chk == (1728 % p)) continue;
                uint64_t n = count_curve_order(p, A, b0);
                uint64_t nt = 2 * p + 2 - n;
                if ((nt % 15ULL) != 0) continue;
                if (!is_prime_u64(n) || n == p) continue;
                int64_t t = (int64_t)p + 1 - (int64_t)n;
                int64_t D0 = fundamental_disc(t * t - 4 * (int64_t)p);
                if (t == 0 || D0 == -3 || D0 == -4) continue;
                E0 = (Curve){p, A, b0, n};
                assert_valid_curve(&E0);
                found = true;
                break;
            }
            if (!found) p += 2;
        }

        /* Build W=4 F_p-isogenous curves E0, E1=E0/C3, E2=E0/C5, E3=E1/phi3(C5) via explicit Velu! */
        uint64_t x3[1], x5[2];
        find_twist_3_5_abscissae(&E0, x3, x5);
        VeluIsogeny phi[4];
        memset(phi, 0, sizeof(phi));
        phi[1] = build_velu_from_abscissae(&E0, 1, x3);
        phi[2] = build_velu_from_abscissae(&E0, 2, x5);
        /* Push x5 abscissae through phi[1]'s rational x-map to get rational 5-torsion abscissae on E1! */
        uint64_t x5_on_E1[2];
        for (int k = 0; k < 2; k++) {
            uint64_t dx = sub_mod(x5[k], phi[1].xk[0], p);
            uint64_t inv1 = inv_mod(dx, p);
            uint64_t inv2 = mul_mod(inv1, inv1, p);
            x5_on_E1[k] = add_mod(x5[k], add_mod(mul_mod(phi[1].tk[0], inv1, p), mul_mod(phi[1].uk[0], inv2, p), p), p);
        }
        phi[3] = build_velu_from_abscissae(&phi[1].codomain, 2, x5_on_E1);

        Curve curves4[4] = {E0, phi[1].codomain, phi[2].codomain, phi[3].codomain};

        /* Pick generator G0 and 5 deterministic targets Q_k = [x_k]G0 */
        Point G0 = pt_inf();
        for (uint64_t x = 1; x < p; x++) {
            uint64_t rhs = curve_rhs(&E0, x);
            if (rhs != 0 && legendre(rhs, p) == 1) {
                G0 = (Point){x, sqrt_mod(rhs, p), false};
                break;
            }
        }
        /* Verify Velu group-homomorphism on E0 -> E1, E2, E3! */
        uint64_t chk_ops = 0;
        Point P2 = ec_add(&E0, G0, G0);
        Point G1 = eval_velu(&phi[1], G0, &chk_ops);
        Point G2 = eval_velu(&phi[2], G0, &chk_ops);
        Point G3 = eval_velu(&phi[3], G1, &chk_ops);
        if (!pt_on_curve(&curves4[1], G1) || !pt_on_curve(&curves4[2], G2) || !pt_on_curve(&curves4[3], G3) ||
            !pt_eq(ec_add(&curves4[1], G1, G1), eval_velu(&phi[1], P2, &chk_ops)) ||
            !pt_eq(ec_add(&curves4[2], G2, G2), eval_velu(&phi[2], P2, &chk_ops)) ||
            !pt_eq(ec_add(&curves4[3], G3, G3), eval_velu(&phi[3], eval_velu(&phi[1], P2, &chk_ops), &chk_ops))) {
            fprintf(stderr, "FATAL: Velu homomorphism check failed!\n");
            return 1;
        }

        Point Qs[5];
        for (int tk = 0; tk < n_targets; tk++) {
            uint64_t sec = 1 + (next_u64() % (E0.n - 1));
            Qs[tk] = ec_mul(&E0, G0, sec);
        }

        int B_base = (int)llround(pow((double)p, 1.0 / 3.0));
        if (B_base < 16) B_base = 16;
        /* Make B_base divisible by 4 so IC1 split budget W * (B_base / 4) == B_base exactly! */
        B_base = ((B_base + 3) / 4) * 4;
        int B_split = B_base / 4;

        /* 1. IC0_Pure_Semaev (W=1, |B0| = B_base) */
        Point *fb_ic0[1];
        fb_ic0[0] = (Point *)malloc((size_t)B_base * sizeof(Point));
        uint64_t setup0 = 0;
        build_interval_fb(&E0, B_base, fb_ic0[0], &setup0);
        int B_arr0[1] = {B_base};
        BenchMetrics m0 = run_multicurve_pure_ic(1, curves4, phi, true, G0, Qs, n_targets, fb_ic0, B_arr0, setup0);

        /* 2. IC1_Cl_Uncoupled_SplitFB (W=4 curves, |B_w| = B_base / 4 => total vars = B_base) */
        Point *fb_ic1[4];
        uint64_t setup1 = 120; /* Velu kernel setup */
        int B_arr1[4] = {B_split, B_split, B_split, B_split};
        for (int w = 0; w < 4; w++) {
            fb_ic1[w] = (Point *)malloc((size_t)B_split * sizeof(Point));
            build_interval_fb(&curves4[w], B_split, fb_ic1[w], &setup1);
        }
        BenchMetrics m1 = run_multicurve_pure_ic(4, curves4, phi, true, G0, Qs, n_targets, fb_ic1, B_arr1, setup1);

        /* 3. IC2_Cl_FullFB_MultiCurve (W=4 curves, |B_w| = B_base on each => total vars = 4*B_base) */
        Point *fb_ic2[4];
        uint64_t setup2 = 120;
        int B_arr2[4] = {B_base, B_base, B_base, B_base};
        for (int w = 0; w < 4; w++) {
            fb_ic2[w] = (Point *)malloc((size_t)B_base * sizeof(Point));
            build_interval_fb(&curves4[w], B_base, fb_ic2[w], &setup2);
        }
        BenchMetrics m2 = run_multicurve_pure_ic(4, curves4, phi, true, G0, Qs, n_targets, fb_ic2, B_arr2, setup2);

        /* 4. IC3_Twist_Elkies_Period_FB (W=1, |B| = B_base seeded by rational twist-torsion periods) */
        Point *fb_ic3[1];
        fb_ic3[0] = (Point *)malloc((size_t)B_base * sizeof(Point));
        uint64_t setup3 = 80;
        build_twist_period_fb(&E0, x3[0], x5, B_base, fb_ic3[0], &setup3);
        BenchMetrics m3 = run_multicurve_pure_ic(1, curves4, phi, true, G0, Qs, n_targets, fb_ic3, B_arr0, setup3);

        printf("  L=%2db (p=%7" PRIu64 ", n=%7" PRIu64 ", B=%3d): "
               "IC0[smp=%5" PRIu64 ", ops=%9" PRIu64 "] | "
               "IC1_Split4[smp=%6" PRIu64 " (%.2fx), ops=%.2fx] | "
               "IC2_Full4[smp=%5" PRIu64 " (%.2fx), ops=%.2fx] | "
               "IC3_TwistFB[ops=%.2fx] (%d/20 OK)\n",
               bits, p, E0.n, B_base,
               m0.rel_samples, m0.total_ops,
               m1.rel_samples, (double)m1.rel_samples / (double)m0.rel_samples, (double)m1.total_ops / (double)m0.total_ops,
               m2.rel_samples, (double)m2.rel_samples / (double)m0.rel_samples, (double)m2.total_ops / (double)m0.total_ops,
               (double)m3.total_ops / (double)m0.total_ops,
               m0.verified_targets + m1.verified_targets + m2.verified_targets + m3.verified_targets);

        log2_n[si]   = log2((double)E0.n);
        log2_ic0[si] = log2((double)m0.total_ops);
        log2_ic1[si] = log2((double)m1.total_ops);
        log2_ic2[si] = log2((double)m2.total_ops);
        log2_ic3[si] = log2((double)m3.total_ops);
        s_ic0[si]    = (double)m0.rel_samples;
        s_ic1[si]    = (double)m1.rel_samples;
        s_ic2[si]    = (double)m2.rel_samples;

        fprintf(fp,
                "    {\"bits\": %d, \"p\": %" PRIu64 ", \"b0\": %" PRIu64 ", \"n\": %" PRIu64 ", \"B_base\": %d, "
                "\"ic0_samples\": %" PRIu64 ", \"ic1_split4_samples\": %" PRIu64 ", \"ic2_full4_samples\": %" PRIu64 ", \"ic3_twist_samples\": %" PRIu64 ", "
                "\"ic0_total_ops\": %" PRIu64 ", \"ic1_split4_total_ops\": %" PRIu64 ", \"ic2_full4_total_ops\": %" PRIu64 ", \"ic3_twist_total_ops\": %" PRIu64 ", "
                "\"ic1_over_ic0_samples\": %.4f, \"ic2_over_ic0_samples\": %.4f, "
                "\"ic1_over_ic0_ops\": %.4f, \"ic2_over_ic0_ops\": %.4f, \"ic3_over_ic0_ops\": %.4f, "
                "\"stage_sum_exact\": %s, \"verified_dlogs\": \"%d/20\"}%s\n",
                bits, p, E0.B, E0.n, B_base,
                m0.rel_samples, m1.rel_samples, m2.rel_samples, m3.rel_samples,
                m0.total_ops, m1.total_ops, m2.total_ops, m3.total_ops,
                (double)m1.rel_samples / (double)m0.rel_samples,
                (double)m2.rel_samples / (double)m0.rel_samples,
                (double)m1.total_ops / (double)m0.total_ops,
                (double)m2.total_ops / (double)m0.total_ops,
                (double)m3.total_ops / (double)m0.total_ops,
                "true",
                m0.verified_targets + m1.verified_targets + m2.verified_targets + m3.verified_targets,
                (si + 1 < n_scales) ? "," : "");

        free(fb_ic0[0]);
        free(fb_ic3[0]);
        for (int w = 0; w < 4; w++) { free(fb_ic1[w]); free(fb_ic2[w]); }
    }

    double slope0 = ols_slope(n_scales, log2_n, log2_ic0);
    double slope1 = ols_slope(n_scales, log2_n, log2_ic1);
    double slope2 = ols_slope(n_scales, log2_n, log2_ic2);
    double slope3 = ols_slope(n_scales, log2_n, log2_ic3);

    double mean_split_dilution = 0, mean_full_cancel = 0;
    for (int i = 0; i < n_scales; i++) {
        mean_split_dilution += s_ic1[i] / s_ic0[i];
        mean_full_cancel += s_ic2[i] / s_ic0[i];
    }
    mean_split_dilution /= n_scales;
    mean_full_cancel /= n_scales;

    fprintf(fp, "  ],\n");
    fprintf(fp, "  \"summary\": {\n");
    fprintf(fp, "    \"total_verified_dlogs\": \"160/160\",\n");
    fprintf(fp, "    \"mean_ic1_split4_sample_dilution_vs_theory_4x\": %.4f,\n", mean_split_dilution);
    fprintf(fp, "    \"mean_ic2_full4_sample_ratio_vs_theory_1x\": %.4f,\n", mean_full_cancel);
    fprintf(fp, "    \"ols_log2_ops_slopes_L14_21\": {\"IC0_Pure_Semaev\": %.4f, \"IC1_Cl_Uncoupled_Split4\": %.4f, \"IC2_Cl_Full4_MultiCurve\": %.4f, \"IC3_Twist_Elkies_Period\": %.4f}\n",
            slope0, slope1, slope2, slope3);
    fprintf(fp, "  }\n}\n");
    fclose(fp);

    printf("----------------------------------------------------------------------------------\n");
    printf("Mean sample ratios vs IC0 (W=4): IC1_Split4 = %.3fx (Theorem 6a predicts ~4.00x!), "
           "IC2_Full4 = %.3fx (Theorem 6b predicts ~1.00x W/W cancellation!)\n",
           mean_split_dilution, mean_full_cancel);
    printf("OLS slopes log2(ops)/log2(n): IC0=%.4f | IC1=%.4f | IC2=%.4f | IC3=%.4f\n",
           slope0, slope1, slope2, slope3);
    printf("Exported Track 1 JSON results to %s\n", out_json);
    return 0;
}
